// Modèle de population neuronale de l'hippocampe (thèse § 2.2.2, tab. 3.2).
// Réécriture de models/hippocamp_model.cpp : mêmes équations, mêmes jacobiennes.
#pragma once

#include "ekf.hpp"

#include <cmath>

namespace npml {

// Paramètres nommés : plus d'arithmétique de pointeurs sur la structure.
// Valeurs par défaut : tableau 3.2 de la thèse.
struct HippocampusParams {
    // Gains synaptiques (mV) : excitation, inhibition lente (dendritique), rapide (somatique)
    double A = 5.0, B = 20.0, G = 50.0;
    // Inverses des constantes de temps synaptiques (s⁻¹)
    double a = 100.0, b = 30.0, g = 350.0;
    // Connectivités
    double C1 = 135.0, C2 = 108.0, C3 = 33.75, C4 = 33.75, C5 = 40.5, C6 = 13.5, C7 = 121.5;
    // Entrée stochastique : moyenne et écart-type
    double input_mean = 90.0, input_std = 2.0;
    // Sigmoïde
    double v0 = 6.0, e0 = 2.5, r = 0.56;
    // Filtre passe-haut de sortie : constante de temps (s) et gain
    double To = 0.32, GPH = 1.0;
    // Variance du bruit de mesure
    double measurement_var = 0.001;
};

class Hippocampus {
public:
    static constexpr int nx = 11;  // état
    static constexpr int ny = 1;   // une électrode
    static constexpr int nw = 1;   // un bruit d'entrée

    explicit Hippocampus(const HippocampusParams& p) : p_(p) {}

    const HippocampusParams& params() const noexcept { return p_; }

    Vec<nx> drift(const Vec<nx>& x) const {
        const auto& p = p_;
        Vec<nx> dx;
        dx(0) = x(5);
        dx(5) = p.A * p.a * sigm(x(1) - x(2) - x(3)) - 2 * p.a * x(5) - p.a * p.a * x(0);
        dx(1) = x(6);
        dx(6) = p.A * p.a * (p.input_mean + p.C2 * sigm(p.C1 * x(0))) - 2 * p.a * x(6) - p.a * p.a * x(1);
        dx(2) = x(7);
        dx(7) = p.B * p.b * (p.C4 * sigm(p.C3 * x(0))) - 2 * p.b * x(7) - p.b * p.b * x(2);
        dx(3) = x(8);
        dx(8) = p.G * p.g * (p.C7 * sigm(p.C5 * x(0) - p.C6 * x(4))) - 2 * p.g * x(8) - p.g * p.g * x(3);
        dx(4) = x(9);
        dx(9) = p.B * p.b * sigm(p.C3 * x(0)) - 2 * p.b * x(9) - p.b * p.b * x(4);
        dx(10) = -x(10) / p.To + p.GPH * (x(6) - x(7) - x(8));
        return dx;
    }

    Mat<nx, nx> drift_jacobian(const Vec<nx>& x) const {
        const auto& p = p_;
        Mat<nx, nx> J = Mat<nx, nx>::Zero();
        for (int i = 0; i < 5; ++i) J(i, i + 5) = 1.0;

        J(5, 0) = -p.a * p.a;  J(5, 5) = -2 * p.a;
        J(6, 1) = -p.a * p.a;  J(6, 6) = -2 * p.a;
        J(7, 2) = -p.b * p.b;  J(7, 7) = -2 * p.b;
        J(8, 3) = -p.g * p.g;  J(8, 8) = -2 * p.g;
        J(9, 4) = -p.b * p.b;  J(9, 9) = -2 * p.b;

        const double ds5 = p.A * p.a * dsigm(x(1) - x(2) - x(3));
        J(5, 1) = ds5;  J(5, 2) = -ds5;  J(5, 3) = -ds5;
        J(6, 0) = p.C1 * p.C2 * p.A * p.a * dsigm(p.C1 * x(0));
        J(7, 0) = p.C3 * p.C4 * p.B * p.b * dsigm(p.C3 * x(0));
        const double ds8 = p.C7 * p.G * p.g * dsigm(p.C5 * x(0) - p.C6 * x(4));
        J(8, 0) = p.C5 * ds8;  J(8, 4) = -p.C6 * ds8;
        J(9, 0) = p.C3 * p.B * p.b * dsigm(p.C3 * x(0));

        J(10, 6) = p.GPH;  J(10, 7) = -p.GPH;  J(10, 8) = -p.GPH;
        J(10, 10) = -1.0 / p.To;
        return J;
    }

    Mat<nx, nw> diffusion(const Vec<nx>&) const {
        Mat<nx, nw> G = Mat<nx, nw>::Zero();
        G(6, 0) = p_.A * p_.a * p_.input_std;
        return G;
    }

    Measurement<nx, ny> measure(const Vec<nx>& x) const {
        Measurement<nx, ny> m{Vec<ny>{x(10)}, Mat<ny, nx>::Zero()};
        m.jacobian(0, 10) = 1.0;
        return m;
    }

    Mat<ny, ny> measurement_noise() const { return Mat<ny, ny>{p_.measurement_var}; }

private:
    double sigm(double u) const { return 2 * p_.e0 / (1 + std::exp(p_.r * (p_.v0 - u))); }
    double dsigm(double u) const { return p_.e0 * p_.r / (1 + std::cosh(p_.r * (p_.v0 - u))); }

    HippocampusParams p_;
};

}  // namespace npml
