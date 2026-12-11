#include <iostream>
#include "implementation.h" 
#include "calc.h"
#include <vector>
#include <cmath>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <string>

#include "imgui.h"
#include "imgui_impl_win32.h"
#include "imgui_impl_dx11.h"
#include "implot.h"
#include <d3d11.h>
extern ID3D11DeviceContext* g_pd3dDeviceContext;
extern IDXGISwapChain* g_pSwapChain;
extern ID3D11RenderTargetView* g_mainRenderTargetView;


// Recombination su itampu kreivemis
// Logaritmines skales - vizualiai
// 
// Isjungti kruvininku judejima - jei judejimas nuo C
// Pakeisti tao / sigmos itakas grafikams
// Mobility - vienos itampos uztenka



// Physical constants
const double eps_0 = 8.854e-12;                             // Vacuum dielectric permittivity (F/m)
const double eps = 3.0;                                     // Material dielectric permittivity
const double k_B = 1.380649e-23;                            // Bolcman constant
const double e_charge = 1.602176634e-19;                    // Electric charge constant

// TOF Simulation values
const double d = 1e-6;                                      // Thickness d = 1 micrometer (m)
const double S = 4e-6;                                      // Area S = 2x2 mm^2 (m^2)
const double T = 300;                                       // Temperature (Kelvin)

const int Nx = 1000;                                        // Number of space layers
const int steps = 10000000;                                 // Number of simulation steps

double dt = 1e-7;                                           //d*d / (mu_p * U * Nx * 1000);
const double dx = d / Nx;                                   // Space step (dx)



// TOF Simulation values for change
const double alpha = 1e7;                                   // Optical absorption coefficient
const double L = 0.01;                                     // Photogenerated charge fraction
double U = 2.0;                                       // Voltage
double beta = 0.0;                                    // Recombination coefficient
bool diffusionEnabled = true;
bool timeDependentMobility = false;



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


std::vector<double> n(Nx, 0.0);
std::vector<double> p(Nx, 0.0);
std::vector<double> E(Nx + 1, U / d);
std::vector<double> E_change(Nx, 0);
std::vector<double> E_prev = E;

std::vector<double> n_current(Nx);
std::vector<double> p_current(Nx);
std::vector<double> n_deltaDrift(Nx, 0.0);
std::vector<double> p_deltaDrift(Nx, 0.0);



// GUI values
std::vector<double> time_history = { 0.0 };
std::vector<double> current_history = { 0.0 };
bool is_running = true;
bool is_finished = false;


bool static updateGUI(int t_step) {
    do {

        MSG msg;
        while (::PeekMessage(&msg, nullptr, 0U, 0U, PM_REMOVE)) {
            ::TranslateMessage(&msg);
            ::DispatchMessage(&msg);
            if (msg.message == WM_QUIT) {
                return false;
            }
        }

        ImGui_ImplDX11_NewFrame();
        ImGui_ImplWin32_NewFrame();
        ImGui::NewFrame();

        ImGui::Begin("Control");
        if (ImGui::Button(is_running ? "Pause" : "Continue")) is_running = !is_running;
        ImGui::SameLine();
        if (is_running) {
            ImGui::Text("Time: %.3e s (Step: %d / %d)", time_history.back(), t_step, steps);
        }
        else {
            ImGui::Text("PAUSE | Time: %.3e s (Step: %d / %d)", time_history.back(), t_step, steps);
        }
        ImGui::End();

        ImGuiViewport* viewport = ImGui::GetMainViewport();
        ImGui::SetNextWindowPos(ImVec2(viewport->WorkPos.x, viewport->WorkPos.y + 85));
        ImGui::SetNextWindowSize(ImVec2(viewport->WorkSize.x, viewport->WorkSize.y - 85));

        ImGui::Begin("TOF graphs");

        float plot_height = (ImGui::GetContentRegionAvail().y - 20.0f) / 3.0f;
        if (plot_height < 250.0f) plot_height = 250.0f;


        ImPlotAxisFlags axis_flags = (is_running && !is_finished) ? ImPlotAxisFlags_AutoFit : ImPlotAxisFlags_None;

        if (ImPlot::BeginPlot("1. Current from time I(t)", ImVec2(-1, plot_height))) {
            ImPlot::SetupAxes("Time t (us)", "Current I (uA)", axis_flags, axis_flags);
            if (!time_history.empty()) {

                std::vector<double> time_us(time_history.size());
                std::vector<double> current_uA(current_history.size());

                for (size_t i = 0; i < time_history.size(); ++i) {
                    time_us[i] = time_history[i] * 1e6;
                    current_uA[i] = current_history[i] * 1e6;
                }
                ImPlot::PlotLine("I(t)", time_us.data(), current_uA.data(), (int)time_us.size());
            }
            ImPlot::EndPlot();
        }

        if (ImPlot::BeginPlot("2. Elektric field E(x)", ImVec2(-1, plot_height))) {
            ImPlot::SetupAxes("Step (1..max)", "Field E (V/m)", axis_flags, axis_flags);
            ImPlot::PlotLine("E(x)", E.data(), (int)E.size(), 1.0, 1.0);
            ImPlot::EndPlot();
        }

        if (ImPlot::BeginPlot("3. Carriers concentration n(x), p(x)", ImVec2(-1, plot_height))) {
            ImPlot::SetupAxes("Step (1..max)", "Concentration (m^-3)", axis_flags, axis_flags);
            ImPlot::PlotLine("Electrons (n)", n.data(), (int)n.size(), 1.0, 1.0);
            ImPlot::PlotLine("Holes (p)", p.data(), (int)p.size(), 1.0, 1.0);
            ImPlot::EndPlot();
        }

        ImGui::End();
        ImGui::Render();

        const float clear_color[4] = { 0.1f, 0.1f, 0.12f, 1.0f };
        g_pd3dDeviceContext->OMSetRenderTargets(1, &g_mainRenderTargetView, nullptr);
        g_pd3dDeviceContext->ClearRenderTargetView(g_mainRenderTargetView, clear_color);
        ImGui_ImplDX11_RenderDrawData(ImGui::GetDrawData());
        g_pSwapChain->Present((is_running && !is_finished) ? 0 : 1, 0);

    } while (!is_running && !is_finished);

    return true;
}


void resetSimulation() {

    // Reset time values
    current_time = 0.0;
    dt = 1e-7;

    // Reset stopping conditions
    last_I_total = 0.0;
    same_I_count = 0;

    // Reset charge and electric field integral
    Q_generated = 0.0;
    E_integral = 0.0;

    // Reset mobility and diffusion values
    mu_n_current = mu_n;
    mu_p_current = mu_p;

    D_n_current = D_n;
    D_p_current = D_p;

    gamma_current = beta * gamma;

    // Reset carrier concentrations
    n.assign(Nx, 0.0);
    p.assign(Nx, 0.0);

    n_current.assign(Nx, 0.0);
    p_current.assign(Nx, 0.0);

    n_deltaDrift.assign(Nx, 0.0);
    p_deltaDrift.assign(Nx, 0.0);

    // Reset electric field
    E.assign(Nx + 1, U / d);
    E_change.assign(Nx, 0.0);
    E_prev = E;

    // Reset current kinetics
    time_history = { 0.0 };
    current_history = { 0.0 };

    is_finished = false;
}


void mainProgram() {

    const double voltages[] = { 0.5, 1.0, 2.0, 5.0 };

    for (int test = 0; test < 8; ++test) {

        U = voltages[test / 2];

        timeDependentMobility = (test % 2 == 1);

        resetSimulation();

        std::cout << "\nTest " << test + 1 << " / 8\n";
        std::cout << "Voltage = " << U << " V\n";

        std::cout << "Time dependent mobility: "
            << (timeDependentMobility ? "ON" : "OFF")
            << "\n";

        // Generates concentrations of electors and holes
        generateChargeCarriers(n, p, d, S, U, L, C, alpha, e_charge, dx, Nx);

        // Calculations initial Charge and Current values
        double I_initial = 0.0;
        calculateInitialValues(n, p, e_charge, S, dx, U, d, mu_n, mu_p, Nx, Q_generated, I_initial);

        current_history[0] = I_initial;


        // Starts simulation loop
        for (int t_step = 0; t_step < steps;) {

            // Calculates average electrical field on the borders of concentration
            for (int i = 0; i < Nx; i++) {
                E_change[i] = 0.5 * (E[i] + E[i + 1]);
            }

            // Defines concentrations for change during the simulation
            n_current = n;
            p_current = p;

            if (timeDependentMobility) {
                mu_n_current = calcMobility(
                    current_time, mu_n, mu_n_inf, tau_n_r);

                mu_p_current = calcMobility(
                    current_time, mu_p, mu_p_inf, tau_p_r);
            }
            else {
                mu_n_current = mu_n;
                mu_p_current = mu_p;
            }
            D_n_current = diffusionEnabled ?
                (k_B * T * mu_n_current) / e_charge : 0.0;
            D_p_current = diffusionEnabled ?
                (k_B * T * mu_p_current) / e_charge : 0.0;
            gamma_current = beta * (e_charge * (mu_n_current + mu_p_current)) / (eps * eps_0);


            // Calculates drift
            if (drift(n, p, n_current, p_current, Nx, mu_n_current, mu_p_current, dt, dx, E_change, n_deltaDrift, p_deltaDrift)) { continue; };

            // Calculates diffusion
            if (diffusionEnabled) {
                if (diffusion(n, p, n_current, p_current, D_n_current, D_p_current, dx, dt, T, mu_n_current, mu_p_current, k_B, e_charge, Nx)) { continue; }
            }

            // Calculates recombination
            if (recombination(n, p, n_current, p_current, gamma_current, dt, Nx)) { continue; };

            // Updates values
            current_time += dt;

            for (int i = 0; i < Nx; ++i) {
                n[i] = n_current[i];
                p[i] = p_current[i];
            }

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
        std::string filename = (timeDependentMobility ? "mobility_dynamic_" : "mobility_constant_") + std::to_string(U) + ".txt";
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
        }

    } // End of kinetics tests

    is_finished = true;
    while (updateGUI(0)) {
    }

    // Closes GUI
    ImGui_ImplDX11_Shutdown();
    ImGui_ImplWin32_Shutdown();
    ImPlot::DestroyContext();
    ImGui::DestroyContext();
}
