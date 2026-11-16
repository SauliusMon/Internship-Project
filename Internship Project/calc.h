#pragma once
#include <vector>

void sanityErrorCheck(const double n_value, const double p_value);

void generateChargeCarriers(std::vector<double>& n, std::vector<double>& p,
    const double d, const double S, const double U, const double L, const double C,
    const double alpha, const double e_charge, const double dx, const int Nx);

void calculatePuasonChange(std::vector<double>& E, double& E_integral, const std::vector<double>& n, const std::vector<double>& p,
    double const U, double const d, double const e_charge, double const eps, double const eps_0, double const dx, int const Nx);


void drift(const std::vector<double>& n, const std::vector<double>& p, std::vector<double>& n_current, std::vector<double>& p_current,
    int Nx, double mu_n, double mu_p, double dt, double dx, std::vector<double>& E_change,
    std::vector<double>& n_deltaDrift, std::vector<double>& p_deltaDrift);


void diffusion(const std::vector<double>& n, const std::vector<double>& p, std::vector<double>& n_current, std::vector<double>& p_current,
    double D_n, double D_p,
    double dx, double dt, double T, double mu_n, double mu_p, double k_B, double e_charge,
    int Nx);

void recombination(const std::vector<double>& n, const std::vector<double>& p, std::vector<double>& n_current, std::vector<double>& p_current,
    double gamma, double dt, int Nx);