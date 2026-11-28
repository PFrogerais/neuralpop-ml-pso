#include "ekf.hpp"
#include "hippocampus.hpp"

#include <chrono>
#include <print>
#include <random>
#include <vector>

using namespace npml;

// ---------------------------------------------------------------------------
// Test 1 : sur un modèle linéaire gaussien, l'EKF est exact. Sa log-vraisemblance
// doit coïncider avec celle de la loi normale jointe de (y_1, ..., y_N).
// ---------------------------------------------------------------------------
struct LinearAR1 {
    static constexpr int nx = 1, ny = 1;
    double phi, q, r;

    Prediction<1> predict(const Vec<1>& x) const {
        return {Vec<1>{phi * x(0)}, Mat<1, 1>{phi}, Mat<1, 1>{q}};
    }
    Measurement<1, 1> measure(const Vec<1>& x) const { return {x, Mat<1, 1>{1.0}}; }
    Mat<1, 1> measurement_noise() const { return Mat<1, 1>{r}; }
};

bool test_linear_exact() {
    const LinearAR1 model{0.95, 0.3, 0.1};
    const double m0 = 1.0, P0 = 2.0;
    const int N = 200;

    std::mt19937_64 rng(42);
    std::normal_distribution<double> n01;
    std::vector<Vec<1>> ys;
    double x = m0 + std::sqrt(P0) * n01(rng);
    for (int k = 0; k < N; ++k) {
        x = model.phi * x + std::sqrt(model.q) * n01(rng);
        ys.push_back(Vec<1>{x + std::sqrt(model.r) * n01(rng)});
    }

    const auto ekf = log_likelihood(model, ys, Vec<1>{m0}, Mat<1, 1>{P0});

    // Loi jointe exacte : y = x + v, x_k = φ^k x_0 + bruit
    Eigen::VectorXd mean(N), y(N), var(N);
    Eigen::MatrixXd Sigma(N, N);
    double v = P0;
    for (int k = 0; k < N; ++k) {
        v = model.phi * model.phi * v + model.q;
        var(k) = v;
        mean(k) = std::pow(model.phi, k + 1) * m0;
        y(k) = ys[k](0);
    }
    for (int i = 0; i < N; ++i)
        for (int j = i; j < N; ++j)
            Sigma(i, j) = Sigma(j, i) = std::pow(model.phi, j - i) * var(i) + (i == j ? model.r : 0.0);
    const Eigen::LLT<Eigen::MatrixXd> chol(Sigma);
    const Eigen::VectorXd e = y - mean;
    const double exact = -0.5 * (N * std::log(2 * std::numbers::pi) +
                                 2 * chol.matrixLLT().diagonal().array().log().sum() + e.dot(chol.solve(e)));

    const double diff = std::abs(*ekf - exact);
    std::println("[test 1] log-vraisemblance EKF = {:.10f}, exacte = {:.10f}, écart = {:.2e}  {}", *ekf, exact,
                 diff, diff < 1e-8 ? "OK" : "ÉCHEC");
    return diff < 1e-8;
}

// ---------------------------------------------------------------------------
// Test 2 : jacobiennes analytiques comparées aux différences finies centrées.
// ---------------------------------------------------------------------------
template <int N, typename F>
Mat<N, N> finite_difference(F&& f, const Vec<N>& x, double eps = 1e-6) {
    Mat<N, N> J;
    for (int i = 0; i < N; ++i) {
        Vec<N> dx = Vec<N>::Zero();
        dx(i) = eps * std::max(1.0, std::abs(x(i)));
        J.col(i) = (f(x + dx) - f(x - dx)) / (2 * dx(i));
    }
    return J;
}

bool test_jacobians() {
    const Hippocampus hippo(HippocampusParams{});
    const Rk4Discretization disc(hippo, 1.0 / 256, 4);
    Vec<11> x;
    x << 0.03, 6.5, 2.0, 1.5, 0.4, -0.5, 3.0, 1.0, -2.0, 0.5, 0.8;

    const auto rel = [](const auto& A, const auto& B) { return (A - B).norm() / B.norm(); };
    const double e_drift = rel(hippo.drift_jacobian(x),
                               finite_difference<11>([&](const Vec<11>& z) { return hippo.drift(z); }, x));
    const double e_rk4 = rel(disc.predict(x).jacobian,
                             finite_difference<11>([&](const Vec<11>& z) { return disc.predict(z).mean; }, x));
    const bool ok = e_drift < 1e-6 && e_rk4 < 1e-6;
    std::println("[test 2] jacobiennes : dérive {:.1e}, RK4 (α=4) {:.1e}  {}", e_drift, e_rk4, ok ? "OK" : "ÉCHEC");
    return ok;
}

// ---------------------------------------------------------------------------
// Démo : profil de vraisemblance en A sur un signal simulé (cf. fig. 3.26).
// ---------------------------------------------------------------------------
constexpr double Fs = 256.0;

// Simule n observations après une période de chauffe (régime stationnaire).
std::vector<Vec<1>> simulate(const Hippocampus& hippo, int n, int resolution, std::uint64_t seed) {
    const Rk4Discretization disc(hippo, 1 / Fs, resolution);
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> noise(0.0, std::sqrt(hippo.params().measurement_var));
    Vec<11> x = Vec<11>::Zero();
    for (int k = 0; k < 2 * Fs; ++k) x = disc.simulate_step(x, rng);  // chauffe : T_B = 2 s
    std::vector<Vec<1>> ys;
    ys.reserve(n);
    for (int k = 0; k < n; ++k) {
        x = disc.simulate_step(x, rng);
        ys.push_back(Vec<1>{hippo.measure(x).mean(0) + noise(rng)});
    }
    return ys;
}

// Initialisation du filtre comme dans la thèse (§ 4.2.1) : deux premiers
// moments d'une trajectoire stationnaire simulée avec une graine FIXE, la même
// pour tous les θ. La vraisemblance devient une fonction déterministe de θ.
std::pair<Vec<11>, Mat<11, 11>> stationary_moments(const Hippocampus& hippo, std::uint64_t seed) {
    const Rk4Discretization disc(hippo, 1 / Fs, 32);
    std::mt19937_64 rng(seed);
    Vec<11> x = Vec<11>::Zero();
    for (int k = 0; k < 2 * Fs; ++k) x = disc.simulate_step(x, rng);
    const int n = 2 * Fs;
    Vec<11> mean = Vec<11>::Zero();
    Mat<11, 11> second = Mat<11, 11>::Zero();
    for (int k = 0; k < n; ++k) {
        x = disc.simulate_step(x, rng);
        mean += x;
        second += x * x.transpose();
    }
    mean /= n;
    return {mean, second / n - mean * mean.transpose()};
}

void demo_profile() {
    HippocampusParams truth;
    truth.A = 6.0, truth.B = 20.0, truth.G = 15.0;  // θ_M5 de la thèse (§ 4.3.3)
    const auto ys = simulate(Hippocampus(truth), 10 * Fs, 32, /*seed=*/2008);
    std::println("\n[démo] signal simulé : θ = (A, B, G) = ({}, {}, {}), {} échantillons à {} Hz, α = 32",
                 truth.A, truth.B, truth.G, ys.size(), Fs);
    std::println("       vraisemblance par EKF + RK4, α = 1 (Δ = 4 ms), B et G fixés\n");
    std::println("    A    log-vraisemblance   temps");

    double best_A = 0, best_L = -std::numeric_limits<double>::infinity();
    for (double A = 4.0; A <= 8.0 + 1e-9; A += 0.25) {
        HippocampusParams p = truth;
        p.A = A;
        const Hippocampus hippo(p);
        const auto t0 = std::chrono::steady_clock::now();
        const auto [x0, P0] = stationary_moments(hippo, /*seed=*/1);
        const auto L = log_likelihood(Rk4Discretization(hippo, 1 / Fs, 1), ys, x0, P0);
        const auto ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (L) {
            std::println("  {:4.2f}  {:16.2f}   {:5.1f} ms", A, *L, ms);
            if (*L > best_L) best_L = *L, best_A = A;
        } else {
            std::println("  {:4.2f}  {:>16}   {:5.1f} ms", A, to_string(L.error()), ms);
        }
    }
    std::println("\n  maximum en A = {:.2f} (vraie valeur : {})", best_A, truth.A);
}

int main() {
    const bool ok = test_linear_exact() & test_jacobians();
    demo_profile();
    return ok ? 0 : 1;
}
