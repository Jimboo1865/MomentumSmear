#include "Particle.h"
#include "DetectorConstants.h"
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <iostream>
#include <cmath>

double assignMass(double randomRoll, int& outCode) {
    // 1. Determine the PDG Code
    // Percents mimicing real life (Muons commented out)
    if (randomRoll < 0.049)               outCode = 11;         // Electron  (4.9%)
    else if (randomRoll < 0.099)          outCode = 13;         // Muon      (5.0%)
    else if (randomRoll < 0.849)          outCode = 211;        // Pion      (75.0%)
    else if (randomRoll < 0.854)          outCode = 321;        // Kaon      (0.5%)
    else if (randomRoll < 0.999)          outCode = 2212;       // Proton    (14.5%)
    else                                  outCode = 1000010020; // Deuteron  (0.1%)

    // 2. Access the database safely
    TDatabasePDG* db = TDatabasePDG::Instance();
    TParticlePDG* part = db->GetParticle(outCode);
    
    // 3. The "Safety Net"
    if (part == nullptr) {
        // This is where the crash was happening. Instead of calling part->Mass(), 
        // we provide a manual "fallback" for common particles.
        if (outCode == 1000010020) return 1.87561; // Deuteron mass in GeV
        if (outCode == 11)         return 0.00051; // Electron mass in GeV
        if (outCode == 13)         return 0.105658; // Muon mass in GeV
        
        std::cerr << "Warning: Could not find code " << outCode << " in PDG. Using 0.0" << std::endl;
        return 0.0;
    }

    return part->Mass();
}

double calculateBetheBloch(double p, double mass) {
    if (p <= 0 || mass <= 0) return 0;

    //Physics Constants
    double K = 0.307075;
    double me = 0.51099895e-3;
    double z = 1.0;

    //P10 constants from namespace
    double Z = TPC::Z;
    double A = TPC::A;
    double I = TPC::I;

    //Kinematics
    double beta = p / std::sqrt( p * p + mass * mass);
    if (beta >= 1.0) beta = 0.999999;
    double gamma = 1.0 / std::sqrt(1.0 - beta * beta);
    double eta = beta * gamma;

    double T_max = (2 * me * eta * eta) / (1 + 2 * gamma * (me / mass) + (me / mass) * (me/ mass));

    //Density Correction
    double delta = 0;
    double x = std::log10(eta);
    if (x >= TPC::x1) {
        delta = 2 * std::log(10) * x - TPC::Cbar;    }
    else if (x >= TPC::x0) {
        double a = (TPC::Cbar - 2 * std::log(10) * TPC::x0) / std::pow((TPC::x1 - TPC::x0), TPC::m_dens);
        delta = 2 * std::log(10) * x - TPC::Cbar + a * std::pow((TPC::x1 - x), TPC::m_dens);
    }

    //Shell Correction
    double C_shell = (0.422377 * std::pow(eta, -2) + 0.0304043 * std::pow(eta, -4)) * 1e-6;

    //Formula
    double term1 = (K * z * z * Z) / (A * beta * beta);
    double term2 = 0.5 * std::log((2 * me * eta * eta * T_max) / (I * I)) - beta * beta - (delta / 2.0) - (C_shell / Z);

    //Scale
    double dedx = term1 * term2 * TPC::scaleFactor;
    return std::max(0.0, dedx);
}