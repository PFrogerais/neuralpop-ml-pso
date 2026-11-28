// Filtre de Kalman étendu et discrétisation RK4 d'un modèle continu-discret.
// Réécriture en C++23 + Eigen de filters/extended_kalman_filter.h et de
// models/continuous_discrete_model.cpp (SRK4_CD_Model).
#pragma once

#include <Eigen/Dense>

#include <cmath>
#include <concepts>
#include <expected>
#include <numbers>
#include <random>
#include <ranges>
#include <stdexcept>
#include <vector>

namespace npml {

template <int Rows, int Cols>
using Mat = Eigen::Matrix<double, Rows, Cols>;
template <int N>
using Vec = Eigen::Matrix<double, N, 1>;

// Résultat de la prédiction d'un pas de temps : moyenne, jacobienne F = ∂x⁺/∂x
// et covariance du bruit d'état accumulé sur le pas.
template <int NX>
struct Prediction {
    Vec<NX> mean;
    Mat<NX, NX> jacobian;
    Mat<NX, NX> noise_cov;
};

// Observation prédite h(x) et sa jacobienne H = ∂h/∂x.
template <int NX, int NY>
struct Measurement {
    Vec<NY> mean;
    Mat<NY, NX> jacobian;
};

// Ce qu'un modèle discret doit fournir pour être filtré.
// Un concept remplace la hiérarchie Markovian_Model / Gaussian_Nonlinear_Model
// et les dynamic_cast : une erreur se voit à la compilation.
template <typename M>
concept DiscreteGaussianModel = requires(const M& m, const Vec<M::nx>& x) {
    { m.predict(x) } -> std::same_as<Prediction<M::nx>>;
    { m.measure(x) } -> std::same_as<Measurement<M::nx, M::ny>>;
    { m.measurement_noise() } -> std::convertible_to<Mat<M::ny, M::ny>>;
};

enum class FilterError {
    InnovationNotPositiveDefinite,  // S = H P Hᵀ + R non définie positive
    NonFiniteState,                 // divergence numérique (NaN / inf)
};

constexpr const char* to_string(FilterError e) noexcept {
    switch (e) {
        case FilterError::InnovationNotPositiveDefinite: return "covariance d'innovation non définie positive";
        case FilterError::NonFiniteState: return "état non fini (divergence)";
    }
    return "erreur inconnue";
}

template <DiscreteGaussianModel Model>
class ExtendedKalmanFilter {
public:
    static constexpr int nx = Model::nx;
    static constexpr int ny = Model::ny;
    using State = Vec<nx>;
    using StateCov = Mat<nx, nx>;
    using Observation = Vec<ny>;

    // Le filtre possède sa copie du modèle : pas de pointeur partagé,
    // pas de question sur qui doit faire le delete.
    ExtendedKalmanFilter(const Model& model, const State& x0, const StateCov& P0)
        : model_(model), x_(x0), P_(P0) {}

    // Un pas prédiction + correction. Renvoie l'incrément de log-vraisemblance,
    // ou une erreur explicite au lieu d'un log(0) silencieux.
    std::expected<double, FilterError> update(const Observation& y) {
        // Prédiction
        const auto [xp, F, Q] = model_.predict(x_);
        const StateCov Pp = F * P_ * F.transpose() + Q;

        // Innovation
        const auto [yp, H] = model_.measure(xp);
        const Mat<ny, ny> R = model_.measurement_noise();
        const Observation e = y - yp;
        const Mat<ny, ny> S = H * Pp * H.transpose() + R;

        // Cholesky : sert à la fois au gain, au déterminant et à la forme
        // quadratique. Aucune inversion explicite de matrice.
        const Eigen::LLT<Mat<ny, ny>> chol(S);
        if (chol.info() != Eigen::Success)
            return std::unexpected(FilterError::InnovationNotPositiveDefinite);

        // K = Pp Hᵀ S⁻¹, obtenu en résolvant S Kᵀ = H Pp (Pp est symétrique)
        const Mat<nx, ny> K = chol.solve(H * Pp).transpose();

        // Correction, covariance sous forme de Joseph : reste symétrique
        // définie positive même avec un gain légèrement imprécis.
        x_ = xp + K * e;
        const StateCov IKH = StateCov::Identity() - K * H;
        P_ = IKH * Pp * IKH.transpose() + K * R * K.transpose();

        if (!x_.allFinite() || !P_.allFinite())
            return std::unexpected(FilterError::NonFiniteState);

        // log N(e ; 0, S) = -½ (ny log 2π + log det S + eᵀ S⁻¹ e)
        const double log_det_S = 2.0 * chol.matrixLLT().diagonal().array().log().sum();
        const double increment =
            -0.5 * (ny * std::log(2.0 * std::numbers::pi) + log_det_S + e.dot(chol.solve(e)));
        log_likelihood_ += increment;
        return increment;
    }

    const State& mean() const noexcept { return x_; }
    const StateCov& covariance() const noexcept { return P_; }
    double log_likelihood() const noexcept { return log_likelihood_; }

private:
    Model model_;
    State x_;
    StateCov P_;
    double log_likelihood_ = 0.0;
};

// Log-vraisemblance approchée d'une séquence d'observations (équivalent de
// Likelihood::evaluate). Fonction pure : mêmes entrées, même résultat.
template <DiscreteGaussianModel Model, std::ranges::input_range Observations>
std::expected<double, FilterError> log_likelihood(const Model& model, const Observations& ys,
                                                  const Vec<Model::nx>& x0,
                                                  const Mat<Model::nx, Model::nx>& P0) {
    ExtendedKalmanFilter<Model> ekf(model, x0, P0);
    for (const auto& y : ys)
        if (auto step = ekf.update(y); !step) return std::unexpected(step.error());
    return ekf.log_likelihood();
}

// ---------------------------------------------------------------------------
// Modèle continu-discret : dX = f(X) dt + G(X) dW,  Y_k = h(X(t_k)) + V_k
// ---------------------------------------------------------------------------
template <typename C>
concept ContinuousGaussianModel = requires(const C& c, const Vec<C::nx>& x) {
    { c.drift(x) } -> std::convertible_to<Vec<C::nx>>;
    { c.drift_jacobian(x) } -> std::convertible_to<Mat<C::nx, C::nx>>;
    { c.diffusion(x) } -> std::convertible_to<Mat<C::nx, C::nw>>;
    { c.measure(x) } -> std::same_as<Measurement<C::nx, C::ny>>;
    { c.measurement_noise() } -> std::convertible_to<Mat<C::ny, C::ny>>;
};

// Discrétisation par Runge-Kutta d'ordre 4 avec `resolution` sous-pas par
// période d'échantillonnage (le α de la thèse). Décorateur : transforme un
// modèle continu en modèle discret filtrable, comme SRK4_CD_Model.
template <ContinuousGaussianModel C>
class Rk4Discretization {
public:
    static constexpr int nx = C::nx;
    static constexpr int ny = C::ny;
    static constexpr int nw = C::nw;

    Rk4Discretization(const C& model, double sampling_period, int resolution = 1)
        : model_(model), h_(sampling_period / resolution), resolution_(resolution) {
        if (resolution < 1 || !(sampling_period > 0.0))
            throw std::invalid_argument("Rk4Discretization : période et résolution doivent être > 0");
    }

    Prediction<nx> predict(const Vec<nx>& x) const {
        Prediction<nx> out{x, Mat<nx, nx>::Identity(), Mat<nx, nx>::Zero()};
        for (int i = 0; i < resolution_; ++i) {
            const Step s = linearized_step(out.mean);
            out.mean = s.mean;
            // Règle de dérivation en chaîne : le dernier sous-pas à gauche.
            out.jacobian = s.Fx * out.jacobian;
            // Bruit du sous-pas : dW ~ N(0, h I), propagé par les sous-pas suivants.
            out.noise_cov = s.Fx * out.noise_cov * s.Fx.transpose() + h_ * s.Fw * s.Fw.transpose();
        }
        return out;
    }

    Measurement<nx, ny> measure(const Vec<nx>& x) const { return model_.measure(x); }
    Mat<ny, ny> measurement_noise() const { return model_.measurement_noise(); }

    // Simulation stochastique au même schéma (bruit injecté dans chaque étage,
    // comme SRK4_CD_Model::Scheme). Le générateur est passé explicitement :
    // la graine est choisie par l'appelant, donc reproductible.
    template <std::uniform_random_bit_generator Rng>
    Vec<nx> simulate_step(const Vec<nx>& x, Rng& rng) const {
        std::normal_distribution<double> normal(0.0, std::sqrt(h_));
        Vec<nx> xi = x;
        for (int i = 0; i < resolution_; ++i) {
            Vec<nw> dw;
            for (auto& w : dw) w = normal(rng);
            const Vec<nx> noise = model_.diffusion(xi) * dw / h_;
            const Vec<nx> k1 = model_.drift(xi) + noise;
            const Vec<nx> k2 = model_.drift(xi + 0.5 * h_ * k1) + noise;
            const Vec<nx> k3 = model_.drift(xi + 0.5 * h_ * k2) + noise;
            const Vec<nx> k4 = model_.drift(xi + h_ * k3) + noise;
            xi += h_ / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        return xi;
    }

    const C& continuous_model() const noexcept { return model_; }

private:
    struct Step {
        Vec<nx> mean;
        Mat<nx, nx> Fx;  // ∂x⁺/∂x
        Mat<nx, nw> Fw;  // ∂x⁺/∂w en w = 0
    };

    // Un sous-pas RK4 et ses jacobiennes par rapport à l'état et au bruit
    // (équivalent de SRK4_CD_Model::Get_Linear_Scheme / Jx_Scheme / Jw_Scheme).
    Step linearized_step(const Vec<nx>& x) const {
        const Mat<nx, nx> I = Mat<nx, nx>::Identity();
        const Mat<nx, nw> Gh = model_.diffusion(x) / h_;

        const Vec<nx> k1 = model_.drift(x);
        const Vec<nx> x2 = x + 0.5 * h_ * k1;
        const Vec<nx> k2 = model_.drift(x2);
        const Vec<nx> x3 = x + 0.5 * h_ * k2;
        const Vec<nx> k3 = model_.drift(x3);
        const Vec<nx> x4 = x + h_ * k3;
        const Vec<nx> k4 = model_.drift(x4);

        const Mat<nx, nx> D1 = model_.drift_jacobian(x);
        const Mat<nx, nx> D2 = model_.drift_jacobian(x2);
        const Mat<nx, nx> D3 = model_.drift_jacobian(x3);
        const Mat<nx, nx> D4 = model_.drift_jacobian(x4);

        const Mat<nx, nx> J1 = D1;
        const Mat<nx, nx> J2 = D2 * (I + 0.5 * h_ * J1);
        const Mat<nx, nx> J3 = D3 * (I + 0.5 * h_ * J2);
        const Mat<nx, nx> J4 = D4 * (I + h_ * J3);

        const Mat<nx, nw> L1 = Gh;
        const Mat<nx, nw> L2 = D2 * (0.5 * h_ * L1) + Gh;
        const Mat<nx, nw> L3 = D3 * (0.5 * h_ * L2) + Gh;
        const Mat<nx, nw> L4 = D4 * (h_ * L3) + Gh;

        return {
            x + h_ / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4),
            I + h_ / 6.0 * (J1 + 2.0 * J2 + 2.0 * J3 + J4),
            h_ / 6.0 * (L1 + 2.0 * L2 + 2.0 * L3 + L4),
        };
    }

    C model_;
    double h_;
    int resolution_;
};

}  // namespace npml
