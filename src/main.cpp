#include "MomentumGenerator.h"
#include "Particle.h"
#include <random>
#include <iostream>
#include <vector>
#include <algorithm>
#include <map>
#include <TDatabasePDG.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TRandom.h>
#include <TGraph.h>
#include <fstream>
#include <iomanip>
#include <TColor.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TLegend.h>
#include <THStack.h>

int main() {
    TDatabasePDG::Instance();
    size_t numPoints= 10000000; //Number of momenta to generate
    double pMin = 0.05; //Minimum momentum
    double pMax = 2.0; //Maximum momentum

    //Generate Momenta
    std::cout << "Generating momenta..." <<std::endl;
    std::vector<double> rawMomenta = generateLogMomenta(numPoints, pMin, pMax);

    //Generate Particles
    std::cout << "Assigning particle identities..." <<std::endl;
    std::vector<Particle> particles;
    particles.reserve(numPoints);

    //Setup random number generator
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<double>rollDist(0.0,1.0);
    std::normal_distribution<double> smearDist(1.0, 0.07);

    double max_dedx = 0.0;
    std::map<int,int> counts;

    // Open output file formatted for ML training
    std::ofstream sigmaOut("training_data.csv");
    sigmaOut << "p_GeV,dedx_arb,pdg_code,label,sigma_e,sigma_mu,sigma_pi,sigma_K,sigma_p,sigma_d\n";
    // sigmaOut << "p_GeV,dedx_arb,pdg_code,label,sigma_e,sigma_pi,sigma_K,sigma_p,sigma_d\n";

    // Define ideal masses
    const double mass_e  = 0.000511;
    const double mass_mu = 0.105658;
    const double mass_pi = 0.139570;
    const double mass_K  = 0.493677;
    const double mass_p  = 0.938272;
    const double mass_d  = 1.875613;

    TH1D* h_sig_mu_e  = new TH1D("h_sig_mu_e", "Muon Sigma (True: e);Sigma;Counts", 200, -30, 30);
    TH1D* h_sig_mu_mu = new TH1D("h_sig_mu_mu", "Muon Sigma (True: #mu);Sigma;Counts", 200, -30, 30);
    TH1D* h_sig_mu_pi = new TH1D("h_sig_mu_pi", "Muon Sigma (True: #pi);Sigma;Counts", 200, -30, 30);

    for (size_t i = 0; i < numPoints; ++i) {
        Particle p;
        p.momentum = rawMomenta[i];

        int code;
        double roll = rollDist(gen);
        p.mass = assignMass(roll, code);
        p.pdgCode = code;

        double expected_dedx = calculateBetheBloch(p.momentum, p.mass);
        p.dedx = expected_dedx;

        // Gaussian smearing
        p.dedx *= smearDist(gen);
        if (p.dedx < 0.0) p.dedx = 0.0;
        
        if (p.dedx > max_dedx) max_dedx = p.dedx;

        // Calculate theoretical values for all hypotheses
        double bb_e  = calculateBetheBloch(p.momentum, mass_e);
        double bb_mu = calculateBetheBloch(p.momentum, mass_mu);
        double bb_pi = calculateBetheBloch(p.momentum, mass_pi);
        double bb_K  = calculateBetheBloch(p.momentum, mass_K);
        double bb_P  = calculateBetheBloch(p.momentum, mass_p);
        double bb_D  = calculateBetheBloch(p.momentum, mass_d);

        // Calculate sigma distance to each mass curve
        double sig_e  = (bb_e  > 0) ? (p.dedx - bb_e)  / (0.07 * bb_e) : 0;
        double sig_mu = (bb_mu > 0) ? (p.dedx - bb_mu) / (0.07 * bb_mu) : 0;
        double sig_pi = (bb_pi > 0) ? (p.dedx - bb_pi) / (0.07 * bb_pi) : 0;
        double sig_K  = (bb_K  > 0) ? (p.dedx - bb_K)  / (0.07 * bb_K) : 0;
        double sig_p  = (bb_P  > 0) ? (p.dedx - bb_P)  / (0.07 * bb_P) : 0;
        double sig_d  = (bb_D  > 0) ? (p.dedx - bb_D)  / (0.07 * bb_D) : 0;

        if (p.momentum >= 0.05 && p.momentum <= 0.07) {
            if (p.pdgCode == 11) h_sig_mu_e->Fill(sig_mu);
            else if (p.pdgCode == 13) h_sig_mu_mu->Fill(sig_mu);
            else if (p.pdgCode == 211) h_sig_mu_pi->Fill(sig_mu);
        }

        // Assign numeric ML label for classification
        int ml_label = 0;
        if (p.pdgCode == 11) ml_label = 0;
        else if (p.pdgCode == 13) ml_label = 1;
        else if (p.pdgCode == 211) ml_label = 2;
        else if (p.pdgCode == 321) ml_label = 3;
        else if (p.pdgCode == 2212) ml_label = 4;
        else if (p.pdgCode == 1000010020) ml_label = 5;

        // Write to .csv file
        sigmaOut << p.momentum << "," << p.dedx << "," << p.pdgCode << "," << ml_label << ","
                 << sig_e << "," << sig_mu << "," << sig_pi << "," << sig_K << "," << sig_p << "," << sig_d << "\n";
        // sigmaOut << p.momentum << "," << p.dedx << "," << p.pdgCode << "," << ml_label << ","
        //          << sig_e << "," << sig_pi << "," << sig_K << "," << sig_p << "," << sig_d << "\n";

        particles.push_back(p);
        counts[p.pdgCode]++;
    }
    sigmaOut.close();

    //Create Histogram with log-spaced X bins to avoid banding, and explicit Y bounds
    const int nBinsX = 1200;
    const int nBinsY = 1200;
    std::vector<double> xBins(nBinsX + 1);
    double logPmin = std::log10(pMin);
    double logPmax = std::log10(pMax);
    for (int i = 0; i <= nBinsX; i++) {
        xBins[i] = std::pow(10, logPmin + i * (logPmax - logPmin) / nBinsX);
    }
    
    TFile* outFile = new TFile("SimulationResults.root", "RECREATE");

    // Color Palette: Blue (few) to Red (lot)
    const Int_t NRGBs = 3;
    const Int_t NCont = 255;
    Double_t stops[NRGBs] = { 0.00, 0.50, 1.00 };
    Double_t red[NRGBs]   = { 0.00, 0.00, 1.00 };
    Double_t green[NRGBs] = { 0.00, 0.00, 0.00 };
    Double_t blue[NRGBs]  = { 1.00, 0.00, 0.00 };
    TColor::CreateGradientColorTable(NRGBs, stops, red, green, blue, NCont);
    gStyle->SetNumberContours(NCont);

    TH2D* h_dedx_opt = new TH2D("h_dedx", "TPC dE/dx vs Momentum;p (GeV/c);dE/dx (arb. units)",
                            nBinsX, xBins.data(), nBinsY, 0.0, 12.0);
    h_dedx_opt->GetYaxis()->SetNdivisions(8, kFALSE);

    TCanvas *c_opt = new TCanvas("c_dedx", "TPC Canvas Scatter", 800, 600);
    c_opt->SetLogx(1);
    h_dedx_opt->Draw("");

    TGraph* gr_scat = new TGraph(particles.size());
    gr_scat->SetMarkerColor(kBlack);
    gr_scat->SetMarkerStyle(1);
    for (size_t i = 0; i < particles.size(); ++i) {
        gr_scat->SetPoint(i, particles[i].momentum, particles[i].dedx);
    }
    gr_scat->Draw("P SAME");

    const int nCurvePoints = 500;
    std::vector<double> idealMasses = {mass_e, mass_mu, mass_pi, mass_K, mass_p, mass_d};
    std::vector<TGraph*> expectedCurves;

    for (size_t i = 0; i < idealMasses.size(); ++i) {
        TGraph* g = new TGraph(nCurvePoints);
        for (int j = 0; j < nCurvePoints; ++j) {
            double p_val = std::pow(10, logPmin + j * (logPmax - logPmin) / (nCurvePoints - 1));
            double y_val = calculateBetheBloch(p_val, idealMasses[i]);
            g->SetPoint(j, p_val, y_val);
        }
        g->SetLineColor(kRed);
        g->SetLineWidth(1);
        g->Draw("L SAME");
        expectedCurves.push_back(g);
    }

    c_opt->SaveAs("particle_scatter.png");
    c_opt->Write();
    h_dedx_opt->Write();
    
    for (auto g : expectedCurves) delete g;
    delete gr_scat;
    delete c_opt;
    delete h_dedx_opt;

    // Sigma plots
    TCanvas *c_sigmas = new TCanvas("c_sigmas", "Sigma Plots", 800, 600);
    gPad->SetLogy();

    THStack *hs = new THStack("hs","Muon Sigma Distribution (0.05 - 0.07 GeV);Sigma;Counts");
    h_sig_mu_e->SetLineColor(kBlue); h_sig_mu_e->SetLineWidth(2);
    h_sig_mu_mu->SetLineColor(kRed); h_sig_mu_mu->SetLineWidth(2);
    h_sig_mu_pi->SetLineColor(kGreen+2); h_sig_mu_pi->SetLineWidth(2);

    hs->Add(h_sig_mu_e);
    hs->Add(h_sig_mu_mu);
    hs->Add(h_sig_mu_pi);

    hs->Draw("nostack HIST");

    auto legend = new TLegend(0.7,0.7,0.9,0.9);
    legend->AddEntry(h_sig_mu_e, "Electron", "l");
    legend->AddEntry(h_sig_mu_mu, "Muon", "l");
    legend->AddEntry(h_sig_mu_pi, "Pion", "l");
    legend->Draw();

    c_sigmas->SaveAs("sigma_distributions_root.png");
    c_sigmas->Write();

    delete hs;
    delete legend;
    delete c_sigmas;
    delete h_sig_mu_e;
    delete h_sig_mu_mu;
    delete h_sig_mu_pi;

    outFile->Close();

    //checks
    std::cout << "Total Partciles: " << particles.size() << std::endl;

    std::cout << "Sample Particle -> Code: " << particles[0].pdgCode 
              << ", Mass: " << particles[0].mass 
              << ", Beta-Gamma: " << particles[0].getBetaGamma() << std::endl;
    std::cout << "\n--- Physics Summary ---" <<std::endl;
    std::cout << "Pions (211):   "<< counts[211] << std::endl;
    std::cout << "Kaon (321):   "<< counts[321] << std::endl;
    std::cout << "Electron (11):   "<< counts[11] << std::endl;
    std::cout << "Muon (13):   "<< counts[13] << std::endl;
    std::cout << "Proton (2212):   "<< counts[2212] << std::endl;
    std::cout << "Duteron (1000010020):   "<< counts[1000010020] << std::endl;

    const double target_p_min = 0.10;
    const double target_p_max = 0.50;

    std::cout << "\nGenerating 2D Matrix Plot for Range ["
    << target_p_min << " - " << target_p_max << " GeV/c]..." << std::endl;

    const int numClasses = 6;
    const char* classLabels[numClasses] = {"Electron", "Muon", "Pion", "Kaon", "Proton", "Deuteron"};

    TH2D* h_matrix = new TH2D("h_matrix", "Particle Identification Matrix;Predicted Class;True CLass",numClasses, 0, numClasses, numClasses, 0, numClasses);

    for(int i = 1; i <= numClasses; ++i) {
        h_matrix->GetXaxis()->SetBinLabel(i, classLabels[i-1]);
        h_matrix->GetYaxis()->SetBinLabel(i, classLabels[i-1]);
    }

    for (const auto& p : particles) {
        if (p.momentum < target_p_min || p.momentum > target_p_max) continue;

        double bb_e = calculateBetheBloch(p.momentum, mass_e);
        double bb_mu = calculateBetheBloch(p.momentum, mass_mu);
        double bb_pi = calculateBetheBloch(p.momentum, mass_pi);
        double bb_K = calculateBetheBloch(p.momentum, mass_K);
        double bb_p = calculateBetheBloch(p.momentum, mass_p);
        double bb_d = calculateBetheBloch(p.momentum, mass_d);

        double sig_e = (bb_e > 0) ? std::abs(p.dedx - bb_e) / (0.07 * bb_e) : 999.0;
        double sig_mu = (bb_mu > 0) ? std::abs(p.dedx - bb_mu) / (0.07 * bb_mu) : 999.0;
        double sig_pi = (bb_pi > 0) ? std::abs(p.dedx - bb_pi) / (0.07 * bb_pi) : 999.0;
        double sig_K = (bb_K > 0) ? std::abs(p.dedx - bb_K) / (0.07 * bb_K) : 999.0;
        double sig_p = (bb_p > 0) ? std::abs(p.dedx - bb_p) / (0.07 * bb_p) : 999.0;
        double sig_d = (bb_d > 0) ? std::abs(p.dedx - bb_d) / (0.07 * bb_d) : 999.0;

        int predicted_idx = 0;
        double min_sig = sig_e;

        if (sig_mu < min_sig) { min_sig = sig_mu; predicted_idx = 1;}
        if (sig_pi < min_sig) { min_sig = sig_pi; predicted_idx = 2;}
        if (sig_K < min_sig) { min_sig = sig_K; predicted_idx = 3;}
        if (sig_p < min_sig) { min_sig = sig_p; predicted_idx = 4;}
        if (sig_d < min_sig) { min_sig = sig_d; predicted_idx = 5;}

        int true_idx = -1;
        if (p.pdgCode == 11) true_idx = 0;
        else if (p.pdgCode ==13) true_idx = 1;
        else if (p.pdgCode ==211) true_idx = 2;
        else if (p.pdgCode ==321) true_idx = 3;
        else if (p.pdgCode ==2212) true_idx = 4;
        else if (p.pdgCode ==1000010020) true_idx = 5;

        if (true_idx != -1) {
            h_matrix->Fill(predicted_idx + 0.5, true_idx + 0.5);
        }
    }

    gStyle->SetOptStat(0);
    gStyle->SetPaintTextFormat(".0f");

    {
        const Int_t NRGBs_mat = 3;
        const Int_t NCont_mat = 255;
        Double_t stops_mat[NRGBs_mat] = {0.00, 0.50, 1.00};
        Double_t red_mat[NRGBs_mat] = {1.00, 0.90, 0.50};
        Double_t green_mat[NRGBs_mat] = {0.96, 0.45, 0.10};
        Double_t blue_mat[NRGBs_mat] = {0.90, 0.10, 0.00};
        TColor::CreateGradientColorTable(NRGBs_mat, stops_mat, red_mat, green_mat, blue_mat, NCont_mat);
        gStyle->SetNumberContours(NCont_mat);
    }

    TCanvas *c_matrix = new TCanvas("c_matrix", "PID Matrix Canvas", 900, 750);
    c_matrix->SetRightMargin(0.15);
    c_matrix->SetBottomMargin(0.12);

    h_matrix->Draw("COLZ TEXT");

    c_matrix->SaveAs("pid_confusion_matrix.png");

    h_matrix->Write();
    delete c_matrix;
    delete h_matrix;

    return 0;
}