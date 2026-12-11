
#include <TFile.h>
#include <TDirectory.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TStyle.h>
#include <iostream>

void plot_min_llh_vs_mc()
{
    gStyle->SetOptStat(0);

    const char* files[3] = {
        "DuneEventRates_2lephadbins_all_test_3.root",
        "DuneEventRates_2lephadbins_all_test_2.root",
        "DuneEventRates_2lephadbins_all_test.root"
    };

    const char* labels[3] = {
        "Quarter MC",
        "Half MC",
        "Full MC"
    };

    double x[3] = {1, 2, 3};
    double y[3] = {0, 0, 0};

    const char* histName = "delm2_23_sam";

    // Extract minimum LLH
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
            return;
        }

        TH1D* hist =
            dynamic_cast<TH1D*>(dir->Get(histName));

        if (!hist) {
            std::cerr << "ERROR: Histogram "
                      << histName << " not found!"
                      << std::endl;
            file->Close();
            return;
        }

        y[i] = hist->GetMinimum();

        std::cout << labels[i]
                  << " : Minimum LLH = "
                  << y[i] << std::endl;

        file->Close();
    }

    // Create canvas
    TCanvas* c = new TCanvas(
        "c",
        "Minimum LLH vs MC size",
        900,
        700
    );

    // Create graph
    TGraph* graph = new TGraph(3, x, y);

    graph->SetTitle(
        "Minimum LLH vs MC sample size;"
        "MC sample size;"
        "Minimum LLH for #Delta m^{2}_{32}"
    );

    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.8);
    graph->SetMarkerColor(kBlue);
    graph->SetLineColor(kBlue);
    graph->SetLineWidth(2);

    graph->GetXaxis()->SetLimits(0.5, 3.5);
    //graph->GetYaxis()->SetLimits(1, 3);
    // Draw graph
    graph->Draw("ALP");
    graph->GetYaxis()->SetRangeUser(0, 3.0);
    // Grid lines
    c->SetGrid();

    // Axis formatting
    graph->GetXaxis()->SetTitleSize(0.045);
    graph->GetYaxis()->SetTitleSize(0.045);

    graph->GetXaxis()->SetLabelSize(0.04);
    graph->GetYaxis()->SetLabelSize(0.04);

    graph->GetYaxis()->SetTitleOffset(1.2);

    // Save plots
    c->SaveAs("Minimum_LLH_delm2_23_vs_MC.pdf");
    c->SaveAs("Minimum_LLH_delm2_23_vs_MC.png");

    // Print results
    std::cout << "\n========== RESULTS =========="
              << std::endl;

    for (int i = 0; i < 3; i++) {
        std::cout << labels[i]
                  << " : " << y[i] << std::endl;
    }

    std::cout << "\nPlots saved successfully!"
              << std::endl;
}

