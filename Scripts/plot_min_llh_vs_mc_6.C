
#include <TFile.h>
#include <TDirectory.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TF1.h>
#include <iostream>
#include <iomanip>

void plot_min_llh_vs_mc_6()
{
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);

    const char* files[3] = {
        "DuneEventRates_4RecoY_qrt1_hlf_dan.root",
        "DuneEventRates_4RecoY_hlf1_dan.root",
        "DuneEventRates_4RecoY_full_wrong.root"
    };

    const char* labels[3] = {
        "Quarter MC",
        "Half MC",
        "Full MC"
    };

    // X-axis: 1/N_MC
    // Infinite = 0, Full = 1, Half = 2, Quarter = 4

    const char* histName = "delm2_23_sam";

    double y[3] = {0, 0, 0};

    // Extract minimum LLH from each ROOT file

    for (int i = 0; i < 3; i++) {

        TFile* file = TFile::Open(files[i], "READ");

        if (!file || file->IsZombie()) {
            std::cerr << "ERROR: Cannot open "
                      << files[i] << std::endl;
            return;
        }

        TDirectory* dir =
            dynamic_cast<TDirectory*>(file->Get("Sample_LLH"));

        if (!dir) {
            std::cerr << "ERROR: Sample_LLH not found!"
                      << std::endl;
            file->Close();
            delete file;
            return;
        }

        TH1D* hist =
            dynamic_cast<TH1D*>(dir->Get(histName));

        if (!hist) {
            std::cerr << "ERROR: Histogram "
                      << histName << " not found!"
                      << std::endl;
            file->Close();
            delete file;
            return;
        }

        y[i] = hist->GetMinimum();

        std::cout << labels[i]
                  << " : Minimum LLH = "
                  << y[i] << std::endl;

        file->Close();
        delete file;
    }

    // Arrange finite MC points:
    // Full MC    = y[2]
    // Half MC    = y[1]
    // Quarter MC = y[0]

    // Infinite MC extrapolation using Full and Half only

    double infiniteValue = 2.0 * y[2] - y[1];

    std::cout << "\nInfinite MC extrapolated value = "
              << infiniteValue << std::endl;

    // Create canvas

    TCanvas* c = new TCanvas(
        "c",
        "Minimum LLH vs MC size",
        900,
        700
    );

    // Finite MC data points:
    // Full = 1, Half = 2, Quarter = 4

    double x_fit[3] = {1, 2, 4};
    double y_fit[3] = {y[2], y[1], y[0]};

    TGraph* dataGraph = new TGraph(3, x_fit, y_fit);

    dataGraph->SetTitle(
        "Minimum LLH vs MC sample size;"
        "1/N_{MC};"
        "Minimum LLH for #Delta m^{2}_{32}"
    );

    dataGraph->SetMarkerStyle(20);
    dataGraph->SetMarkerSize(1.8);
    dataGraph->SetMarkerColor(kBlue);

    dataGraph->GetXaxis()->SetLimits(-0.2, 4.3);
    dataGraph->GetYaxis()->SetRangeUser(0, 6.0);

    // Draw finite MC points without connecting lines

    dataGraph->Draw("AP");

    // Linear fit using ALL THREE finite MC points
    // LLH = a + b*(1/N_MC)

    TF1* fit = new TF1(
        "fit",
        "pol1",
        0,
        4
    );

    dataGraph->Fit(fit, "QR");

    fit->SetLineColor(kRed);
    fit->SetLineWidth(3);

    // Draw only the fit line

    fit->Draw("SAME");

    // Infinite MC point as a blue X at x = 0
    // This point is NOT included in the fit

    double x_inf[1] = {0};
    double y_inf[1] = {infiniteValue};

    TGraph* infinitePoint = new TGraph(
        1,
        x_inf,
        y_inf
    );

    infinitePoint->SetMarkerStyle(5);
    infinitePoint->SetMarkerSize(2.5);
    infinitePoint->SetMarkerColor(kBlue);

    infinitePoint->Draw("P SAME");

    // Redraw finite MC points on top

    dataGraph->Draw("P SAME");

    // Axis formatting

    dataGraph->GetXaxis()->SetTitleSize(0.045);
    dataGraph->GetYaxis()->SetTitleSize(0.045);

    dataGraph->GetXaxis()->SetLabelSize(0.04);
    dataGraph->GetYaxis()->SetLabelSize(0.04);

    dataGraph->GetYaxis()->SetTitleOffset(1.2);

    // Grid

    c->SetGrid();

    // Print fit results

    double intercept = fit->GetParameter(0);
    double slope = fit->GetParameter(1);

    double interceptError = fit->GetParError(0);
    double slopeError = fit->GetParError(1);

    std::cout << "\n========== LINEAR FIT RESULTS =========="
              << std::endl;

    std::cout << std::setprecision(6);

    std::cout << "Fit function: LLH = a + b*(1/N_MC)"
              << std::endl;

    std::cout << "Intercept (infinite MC) = "
              << intercept << " +/- "
              << interceptError << std::endl;

    std::cout << "Slope = "
              << slope << " +/- "
              << slopeError << std::endl;

    std::cout << "Chi2/NDF = "
              << fit->GetChisquare() << " / "
              << fit->GetNDF() << std::endl;

    std::cout << "Fit probability = "
              << fit->GetProb() << std::endl;

    // Compare fit intercept with Full/Half extrapolation

    std::cout << "\n========== EXTRAPOLATION COMPARISON =========="
              << std::endl;

    std::cout << "Full/Half extrapolation = "
              << infiniteValue << std::endl;

    std::cout << "Linear fit intercept = "
              << intercept << std::endl;

    std::cout << "Difference = "
              << intercept - infiniteValue << std::endl;

    // Save plots

    c->SaveAs("Minimum_LLH_delm2_23_vs_MC_6.pdf");
    c->SaveAs("Minimum_LLH_delm2_23_vs_MC_6.png");

    std::cout << "\nPlots saved successfully!"
              << std::endl;
}

