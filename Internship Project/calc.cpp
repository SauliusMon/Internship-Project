#include <vector>
#include <string>
#include <stdexcept>
#include <iostream>
#include <fstream>
#include <iomanip>


bool timeStepChange(const double n_value, const double p_value, double& dt) {
    if (n_value < 0.0 || p_value < 0.0) {
        dt *= 0.8;
        return true;
    }
    return false;
}


void generateChargeCarriers(std::vector<double>& n, std::vector<double>& p,
    const double d, const double S, const double U, const double L, const double C, 
    const double alpha, const double e_charge, const double dx, const int Nx) {

    double N0 = (L * C * std::abs(U) * alpha) / ((1.0 - std::exp(-alpha * d)) * e_charge * S);

    for (int i = 0; i < Nx; ++i) {
        n[i] = N0 * std::exp(-alpha * (i * dx));
        p[i] = n[i];
     }
}

void calculateInitialValues(const std::vector<double>& n, const std::vector<double>& p,
    double e_charge, double S, double dx, double U, double d, double mu_n, double mu_p, int Nx,
    double& Q_generated, double& I_initial)
{
    Q_generated = 0.0;
    I_initial = 0.0;

    for (int i = 0; i < Nx; ++i) {
        Q_generated += e_charge * S * dx * n[i];

        I_initial += e_charge * S / Nx * (U / d) *
            (n[i] * mu_n + p[i] * mu_p);
    }
}


void saveRecombinationResults(
    const std::vector<double>& time_history, const std::vector<double>& current_history, double beta, double Q_generated)
{
    double Q = 0.0;

    for (size_t i = 1; i < time_history.size(); ++i) {

        double delta_t =
            time_history[i] - time_history[i - 1];

        Q += 0.5 * (current_history[i] +
            current_history[i - 1]) * delta_t;
    }

    double Q_normalized = Q / Q_generated;

    std::cout << "\nBeta = " << beta << "\n";
    std::cout << "Collected charge = " << Q << " C\n";
    std::cout << "Generated charge = " << Q_generated << " C\n";
    std::cout << "Q / Q_generated = " << Q_normalized << "\n";

    std::ofstream recombFile(
        "recombination.txt", std::ios::app);

    if (recombFile.is_open()) {
        recombFile << std::scientific
            << std::setprecision(10);

        recombFile << beta << "\t"
            << Q << "\t"
            << Q_normalized << "\n";

        recombFile.close();
    }
}


void calculatePuasonChange(std::vector<double>& E, double& E_integral, const std::vector<double>& n, const std::vector<double>& p,
    double const U, double const d, double const e_charge, double const eps, double const eps_0, double const dx, int const Nx) {


    // Poisson equation
    for (int i = 1; i <= Nx; ++i)
    {
        E[i] = E[i - 1] +
            e_charge * (n[i - 1] - p[i - 1])
            / eps / eps_0 * dx;
    }

    // Electric field integral (trapezoidal rule)
    E_integral = 0.0;

    for (int i = 0; i < Nx; ++i)
    {
        E_integral += 0.5 * (E[i] + E[i + 1]) * dx;
    }

    // Electric field correction
    double corr = (U - E_integral) / d;

    for (int i = 0; i <= Nx; ++i)
    {
        E[i] += corr;
    }
}


bool drift(const std::vector<double>& n, const std::vector<double>& p, std::vector<double>& n_current, std::vector<double>& p_current,
    int Nx, double mu_n, double mu_p, double& dt, double dx, std::vector<double>& E_change,
    std::vector<double>& n_deltaDrift, std::vector<double>& p_deltaDrift)
{
    //Absolute vertes kitoje vietoje
    n_deltaDrift[0] = n[0] * (mu_n * std::abs(E_change[0])) * dt / dx;
    p_deltaDrift[0] = p[0] * (mu_p * std::abs(E_change[0])) * dt / dx;

    if (E_change[0] > 0) {
        n_current[0] -= n_deltaDrift[0];
        n_current[1] += n_deltaDrift[0];

        p_current[0] -= p_deltaDrift[0];
    }
    else if (E_change[0] < 0) {
        n_current[0] -= n_deltaDrift[0];

        p_current[0] -= p_deltaDrift[0];
        p_current[1] += p_deltaDrift[0];
    }

    int last = Nx - 1;

    n_deltaDrift[last] = n[last] * (mu_n * std::abs(E_change[last])) * dt / dx;
    p_deltaDrift[last] = p[last] * (mu_p * std::abs(E_change[last])) * dt / dx;

    if (E_change[last] > 0) {
        p_current[last] -= p_deltaDrift[last];
        p_current[last - 1] += p_deltaDrift[last];

        n_current[last] -= n_deltaDrift[last];
    }
    else if (E_change[last] < 0) {
        p_current[last] -= p_deltaDrift[last];

        n_current[last] -= n_deltaDrift[last];
        n_current[last - 1] += n_deltaDrift[last];
    }

    if (timeStepChange(n_current[0], p_current[0], dt)) { return true; };
    if (timeStepChange(n_current[last], p_current[last], dt)) { return true; };


    for (int i = 1; i < Nx - 1; ++i) {

        n_deltaDrift[i] = n[i] * (mu_n * std::abs(E_change[i])) * dt / dx;

        if (E_change[i] > 0) {
            n_current[i] -= n_deltaDrift[i];
            n_current[i + 1] += n_deltaDrift[i];
        }
        else if (E_change[i] < 0) {
            n_current[i] -= n_deltaDrift[i];
            n_current[i - 1] += n_deltaDrift[i];
        }

        p_deltaDrift[i] = p[i] * (mu_p * std::abs(E_change[i])) * dt / dx;

        if (E_change[i] < 0) {
            p_current[i] -= p_deltaDrift[i];
            p_current[i + 1] += p_deltaDrift[i];
        }
        else if (E_change[i] > 0) {
            p_current[i] -= p_deltaDrift[i];
            p_current[i - 1] += p_deltaDrift[i];
        }
        if (timeStepChange(n_current[i], p_current[i], dt)) { return true; };
    }
    return false;
}

/*
DERRIVED FORMULAS

Q = e * V{volume} * n{concentration} = e * S * dx * n;
I = dQ/dt; 
I = j{current density} * S;
(0)

(Provided formula)
j = e * D * (dn/dx); 
(1)

(0)==>>
I = e * S * dx * (dn/dt);
(0)==>>
j * S = e * S * dx * (dn/dt);
==>>
j = e * dx * (dn/dt);
(1)==>>
e * D * (dn/dx) = e * dx * (dn/dt);
==>>
D * (dn {difference between neighboring cells} /dx) * (1/dx) * dt = dn;

*/
// DEL DIFUZIJOS NEGALI ISEITI IS BANDINIO
bool diffusion(const std::vector<double>& n, const std::vector<double>& p, std::vector<double>& n_current, std::vector<double>& p_current,
    double D_n, double D_p,
    double dx, double& dt, double T, double mu_n, double mu_p, double k_B, double e_charge,
    int Nx) 
{

    // Should ELECTROS and HOLES be able to exit because of diffusion?

    // Assuuming constant dx & dt during the working time:
    double alpha_n = (D_n * dt) / (dx * dx);
    double alpha_p = (D_p * dt) / (dx * dx);

    if (alpha_n > 0.45 || alpha_p > 0.45) {
        dt *= 0.8;
        return true;
    }

    
    // Solving the boundary of i = 0 separately:
    // Flow of Electrons due to diffusion TO the side of the current
    double flowC_n = alpha_n * (n[0] - n[1]);
    // Flow of Electrons due to diffusion TO the opposite side of the current
    double flowOppC_n = 0.0;

    // In a case of positive / negative numbers - the flow either adds or subtracts
    n_current[0] = n_current[0] - flowC_n;


    // Same thing here for the holes (can't pass through right side)
    double flowC_p = alpha_p * (p[0] - p[1]);
    double flowOppC_p = 0.0;
    p_current[0] = p_current[0] - flowC_p;


    // Solving the boundary of i = Nx separately:
    int last = Nx - 1;

    flowOppC_n = alpha_n * (n[last] - n[last - 1]);
    n_current[last] = n_current[last] - flowOppC_n;

    flowOppC_p = alpha_p * (p[last] - p[last - 1]);
    p_current[last] = p_current[last] - flowOppC_p;


    if (timeStepChange(n_current[0], p_current[0], dt)) { return true; };
    if (timeStepChange(n_current[last], p_current[last], dt)) { return true; };


    for (int i = 1; i < Nx - 1; ++i) {

        // Same thing here for the electrons
        flowC_n = alpha_n * (n[i] - n[i + 1]);
        flowOppC_n = alpha_n * (n[i] - n[i - 1]);
        n_current[i] = n_current[i] - flowC_n - flowOppC_n;
        
        // Same thing here for the holes
        double flowC_p = alpha_p * (p[i] - p[i + 1]);
        double flowOppC_p = alpha_p * (p[i] - p[i - 1]);
        p_current[i] = p_current[i] - flowC_p - flowOppC_p;


        if (timeStepChange(n_current[i], p_current[i], dt)) { return true; }; 
    }
    return false;
}



/*
FORMULAS USED

gamma = e(mu_n + mu_p) / (eps_0 * eps) (1);
n_updated = gamma * n * p * dt;

*/

bool recombination(const std::vector<double>& n, const std::vector<double>& p, std::vector<double>& n_current, std::vector<double>& p_current,
    double gamma, double& dt, int Nx) {
    for (int i = 0; i < Nx; ++i) {
        double recombined =  1 * gamma * n[i] * p[i] * dt;

        n_current[i] -= recombined;
        p_current[i] -= recombined;

        if (timeStepChange(n_current[i], p_current[i], dt)) { return true; };
    }
    return false;
}