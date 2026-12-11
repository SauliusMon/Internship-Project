#include <iostream>
#include "implementation.h" 
#include "calc.h"
#include <vector>
#include <cmath>
#include <fstream>


const double eps_0 = 8.854e-12;         // Vacuum dielectric permittivity (F/m)
const double eps = 3.0;                 // Material dielectric permittivity
const double d = 1e-6;                  // Thickness d = 1 micrometer (m)
const double S = 4e-6;                  // Area S = 2x2 mm^2 (m^2)
const double U = 3.0;                   // Voltage U = 3 V (or 6 V)
const double mu_n = 1e-7;               // Electron mobility (m^2/Vs)
const double mu_p = 5e-12;               // Hole mobility (m^2/Vs)


const int Nx = 1000;                     // Number of space layers
const double dx = d / Nx;               // Space step (dx)


<<<<<<< Updated upstream
const double dt = 1e-10;     //d*d / (mu_p * U * Nx * 1000);                // Picosecond order step
const int steps = 10000000;                                  // Number of simulation steps
=======

// TOF Simulation values
const double d = 1e-6;                                      // Thickness d = 1 micrometer (m)
const double S = 4e-6;                                      // Area S = 2x2 mm^2 (m^2)
const double T = 300;                                       // Temperature (Kelvin)

const int Nx = 1000;                                        // Number of space layers
const int steps = 10000000;                                 // Number of simulation steps

double dt = 1e-7;                                           //d*d / (mu_p * U * Nx * 1000);
const double dx = d / Nx;                                   // Space step (dx)



// TOF Simulation values for change
const double U = 2.0;                                       // Voltage
const double alpha = 1e7;                                   // Optical absorption coefficient
const double L = 0.10;                                      // Photogenerated charge fraction
double beta = 0.0;                                    // Recombination coefficient
const bool timeDependentMobility = false;
bool diffusionEnabled = true;


// Electron / Hole mobility values:
const double mu_n = 1e-7;                                   // Electron mobility (m^2/Vs)
const double mu_p = 1e-7;                                   // Hole mobility (m^2/Vs)

const double sigma_n_meV = 80;                              // 50-110 meV
const double sigma_p_meV = 100;
const double sigma_n = sigma_n_meV * e_charge * 1e-3;       // Convertion to J
const double sigma_P = sigma_p_meV * e_charge * 1e-3;       // Convertion to J
const double A = 0.2;                                       // 0.1-0.4
const double tau_n_r = 15e-9;                               // 1 nano-s -> 1 micro-s
const double tau_p_r = 3e-6;



// Values for calculation as const
const double D_n = (k_B * T * mu_n) / e_charge;                 // Diffusion constant electrons (m^2/s)
const double D_p = (k_B * T * mu_p) / e_charge;                 // Diffusion constant holes (m^2/s)

const double C = (eps_0 * eps * S) / d;                         // Capacitance

double gamma = (e_charge * (mu_n + mu_p)) / (eps * eps_0);      // Gamma coefficient (probability that electron and hole collide)

const double mu_n_inf = mu_n * std::exp(-A * (sigma_n / (k_B * T)) * (sigma_n / (k_B * T)));
const double mu_p_inf = mu_p * std::exp(-A * (sigma_P / (k_B * T)) * (sigma_P / (k_B * T)));
// Final speed of electrons/holes

double calcMobility(double t, double mu_start, double mu_end, double tau) {
    return mu_end + (mu_start - mu_end) * std::exp(-t / tau);
}



// Definining init container values
double mu_n_current = mu_n;
double mu_p_current = mu_p;
double D_n_current = D_n;
double D_p_current = D_p;
double gamma_current = gamma;

double last_I_total = 0;
int same_I_count = 0;
double current_time = 0.0;

double E_integral = 0;
double Q_generated = 0.0;
>>>>>>> Stashed changes


std::vector<double> n(Nx, 0.0);
std::vector<double> p(Nx, 0.0);
std::vector<double> E(Nx, U / d);
std::vector<double> E_prev = E;


const double k_B = 1.380649e-23;                            // Bolcman constant
const double e_charge = 1.602176634e-19;                    // Electric charge constant
const double T = 300;                                       // Temperature (Kelvin)


const double D_n = (k_B * T * mu_n) / e_charge;             // Diffusion constant electrons (m^2/s)
const double D_p = (k_B * T * mu_p) / e_charge;             // Diffusion constant holes (m^2/s)


const double gamma = (e_charge * (mu_n + mu_p)) / (eps * eps_0);    // Gamma coefficient (probability that electron and hole collide)


const double alpha = 20e2;
const double L = 0.1;
const double C = (eps_0 * eps * S) / d;


void mainProgram() {
    //double N0 = 1e17;                    // Generated couples density

<<<<<<< Updated upstream
    //for (int i = 0; i < Nx; ++i) {
    //    n[i] = N0 * std::exp(-alpha * (i * dx));
    //    p[i] = n[i];
    //}

    system("start cmd /k \"C:\\Users\\Sauls\\AppData\\Local\\Programs\\Python\\Python312\\python.exe plotData.py\"");
=======
    for (int test = 0; test < 5; ++test) {

        beta = test;
        
        resetSimulation();

        std::cout << "\nTest " << test + 1 << " / 5\n";
        std::cout << "Beta = " << beta << "\n";

        // Generates concentrations of electors and holes
        generateChargeCarriers(n, p, d, S, U, L, C, alpha, e_charge, dx, Nx);

        // Calculations initial Charge and Current values
        double I_initial = 0.0;
        calculateInitialValues(n, p, e_charge, S, dx, U, d, mu_n, mu_p, Nx, Q_generated, I_initial);

        current_history[0] = I_initial;
>>>>>>> Stashed changes


    double N0 = (L * C * U * alpha) / ((1.0 - std::exp(-alpha * d)) * e_charge * S);

    for (int i = 0; i < Nx; ++i) {
        n[i] = N0 * std::exp(-alpha * ( i * dx));
        p[i] = n[i];
    }


    std::ofstream outfile("C:\\Users\\Sauls\\source\\repos\\Internship Project\\Internship Project\\tof_rezultatai.csv");
    outfile << "Laikas_s,Srove_A\n";
    outfile.flush();

    
    double last_I_total = 0;
    int same_I_count = 0;

    std::vector<double> n_old = n;
    std::vector<double> p_old = p;


    for (int t_step = 0; t_step < steps; ++t_step) {

        std::vector<double> n_driftUpdate = n;
        std::vector<double> p_driftUpdate = p;

        std::vector<double> n_deltaDrift(Nx, 0.0);
        std::vector<double> p_deltaDrift(Nx, 0.0);


        // Calculate drift
        drift(n, p, n_driftUpdate, p_driftUpdate, Nx, mu_n, mu_p, dt, dx, E, n_deltaDrift, p_deltaDrift);
        
        //n = n_driftUpdate;
        //p = p_driftUpdate;



        std::vector<double> n_diffusionUpdate = n;
        std::vector<double> p_diffusionUpdate = p;

        // Calculate diffusion
        //diffusion(n, p, n_diffusionUpdate, p_diffusionUpdate, D_n, D_p, dx, dt, T, mu_n, mu_p, k_B, e_charge, Nx);

        //n = n_diffusionUpdate;
        //p = p_diffusionUpdate;



        std::vector<double> n_recombinationUpdate = n;
        std::vector<double> p_recombinationUpdate = p;

        // Calculate recombination
        //recombination(n, p, n_recombinationUpdate, p_recombinationUpdate, gamma, dt, Nx);

        //n = n_recombinationUpdate;
        //p = p_recombinationUpdate;


        // Updating values
        for (int i = 0; i < Nx; ++i) {
            double delta_n_drift = n_driftUpdate[i] - n[i];
            double delta_n_diff = n_diffusionUpdate[i] - n[i];
            double delta_n_rec = n_recombinationUpdate[i] - n[i];

            double delta_p_drift = p_driftUpdate[i] - p[i];
            double delta_p_diff = p_diffusionUpdate[i] - p[i];
            double delta_p_rec = p_recombinationUpdate[i] - p[i];

            n[i] = n[i] + delta_n_drift + delta_n_diff + delta_n_rec;
            p[i] = p[i] + delta_p_drift + delta_p_diff + delta_p_rec;

            if (delta_n_rec != 0.0) {
                std::cout << "";
            }

            if (n[i] < 0.0) {
                std::string error_msg = "Numerical instability: Electron concentration went negative at cell";
                throw std::runtime_error(error_msg);
            }
            if (p[i] < 0.0) {
                std::string error_msg = "Numerical instability: Hole concentration went negative at cell";
                throw std::runtime_error(error_msg);
            }
        }


        // Puasono equation: dE/dx = e(n-p)/(eps*eps_0)
        double integral_E = E[0] * dx;
        for (int i = 1; i < Nx; ++i) {
            double rho = e_charge * (p[i] - n[i]);
            E[i] = E[i - 1] + rho / (eps * eps_0) * dx;
            integral_E += E[i] * dx;
        }

        // Voltage correction: U = integral(E dx)
        double correction = (U - integral_E) / d;
        for (int i = 0; i < Nx; ++i) {
            E[i] += correction;
        }


        // Calculating total current
        double I_total = 0.0;
        for (int i = 0; i < Nx; ++i) {
            // Dreifo srovės tankis: j_dr = e * E * (n*mu_n + p*mu_p) TIEK KIEK ISEINA -> n[i]
            
            //double j_dr = e_charge * E[i] * ((n_driftUpdate[i] - n_old[i]) * mu_n + (p_driftUpdate[i] - p_old[i]) * mu_p);
            //double j_dr = e_charge * E[i] * (n[i] * mu_n + p[i] * mu_p);
            double j_dr = e_charge * ((n_deltaDrift[i]) + (p_deltaDrift[i])) * dx / dt;

            // Poslinkio srovės tankis: j_sl = eps*eps_0 * dE/dt - integralas 0
            double j_sl = eps * eps_0 * (E[i] - E_prev[i]) / dt;

            // Pilnutinė srovė
            I_total += (j_dr + j_sl) * S / Nx; //dx / (S * Nx);
        }

        if (t_step * dt > 6e-6) {
            break;
        }

        E_prev = E;


        if (t_step % 100 == 0) {
            std::ofstream appendfile("C:\\Users\\Sauls\\source\\repos\\Internship Project\\Internship Project\\tof_rezultatai.csv", std::ios::app);
            appendfile << t_step * dt << "," << I_total << "\n";
            appendfile.close();
            outfile.flush();

            //std::cout << t_step * dt << "," << I_total << "\n";
            //std::cout.flush();

            if (std::abs(I_total - last_I_total) < 1e-15) {
                same_I_count++;
            }
            else {
                same_I_count = 1;
                last_I_total = I_total;
            }

            if (same_I_count >= 10) {
                break;
            }
<<<<<<< Updated upstream
=======

            // Puason equation: dE/dx = e(n-p)/(eps*eps_0)
            calculatePuasonChange(E, E_integral, n, p, U, d, e_charge, eps, eps_0, dx, Nx);


            if (t_step % 100 == 0) {
                // Calculating total current
                double I_total = 0.0;
                for (int i = 0; i < Nx; ++i) {

                    // Drift current density: j_dr = e * E * (n*mu_n + p*mu_p)
                    double sign_E = (E_change[i] >= 0.0) ? 1.0 : -1.0;
                    double j_dr = sign_E * e_charge * ((n_deltaDrift[i]) + (p_deltaDrift[i])) * dx / dt;


                    // Diffusion current density: j_diff = e * (D_p * dp/dx - D_n * dn/dx):
                    int i_next = (i + 1 < Nx) ? i + 1 : i;
                    int i_prev = (i - 1 >= 0) ? i - 1 : i;
                    // If distance is 2 - it multiplies it by 2dx. Otherwise (on sides - once)
                    double denominator = (i_next - i_prev) * dx;

                    double dn_dx = (n[i_next] - n[i_prev]) / denominator;
                    double dp_dx = (p[i_next] - p[i_prev]) / denominator;

                    double j_diff = e_charge * (D_p_current * dp_dx - D_n_current * dn_dx);

                    // Displacement current density: j_sl = eps*eps_0 * dE/dt - integral 0
                    double j_sl = eps * eps_0 * ((E[i] + E[i + 1]) / 2.0 - (E_prev[i] + E_prev[i + 1]) / 2.0) / dt;

                    // Full current
                    I_total += (j_sl + j_dr + j_diff) * S / Nx;
                }


                // Shows GUI
                time_history.push_back(current_time);
                current_history.push_back(I_total);
                updateGUI(t_step);


                // Used to break the loop
                if (std::abs(I_total - last_I_total) < 1e-12) {
                    same_I_count++;
                }
                else {
                    same_I_count = 1;
                    last_I_total = I_total;
                }
                if (same_I_count >= 10) {
                    break;
                }
            }

            E_prev = E;
            dt *= 1.1;
            ++t_step;
        }

        //saveRecombinationResults(time_history, current_history, beta, Q_generated);

        // Writes data to external text file
        //std::string filename = std::string(diffusionEnabled ? "diffusion_on_" : "diffusion_off_") + std::to_string(U) + ".txt";
        /*std::string filename = "kinetics_beta_" + std::to_string(beta) + ".txt";
        std::ofstream outFile(filename);

        if (outFile.is_open()) {
            outFile << "Time(s)\tCurrent(A)\n";
            outFile << std::scientific << std::setprecision(10);

            for (size_t i = 0; i < time_history.size(); ++i) {
                outFile << time_history[i] << "\t" << current_history[i] << "\n";
            }
            outFile.close();
            std::cout << "Data saved to " << filename << "\n";
        }
        else {
            std::cerr << "Error: Could not open file for writing.\n";
>>>>>>> Stashed changes
        }
        */
    }

    outfile.close();
    std::cout << "Calculations done";

}