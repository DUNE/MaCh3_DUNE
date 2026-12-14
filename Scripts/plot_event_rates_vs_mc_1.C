#include <TFile.h>
#include <TDirectory.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TStyle.h>
#include <iostream>
#include <iomanip>

void plot_event_rates_vs_mc_1()
{
    gStyle->SetOptStat(0);

    // Input ROOT files
    const char* files[3] = {
        "DuneEventRates_4RecoY_qrt1_hlf_dan.root",
        "DuneEventRates_4RecoY_hlf1_dan.root",
        "DuneEventRates_4RecoY_full_wrong.root"
    };

    const char* mcLabels[3] = {
        "Quarter MC",
        "Half MC",
        "Full MC"
    };

    // X-axis: 1/N_MC
    double x[3] = {4, 2, 1};

    // Event-rate histogram names
    const char* histNames[4] = {
        "data_FC_numuselec",
        "data_FC_nueselec",
        "data_PC_numuselec",
        "data_PC_nueselec"
    };

    const char* labels[4] = {
        "FC numu",
        "FC nue",
        "PC numu",
        "PC nue"
    };

    const int colours[4] = {
        kBlue,
        kRed,
        kGreen+2,
        kMagenta
    };

    // Store event rates
    double rates[4][3] = {{0}};

    // Read event rates from each file
    for (int i = 0; i < 3; i++) {

        TFile* file = TFile::Open(files[i], "READ");

        if (!file || file->IsZombie()) {
            std::cerr << "ERROR opening "
                      << files[i] << std::endl;
            return;
        }

        TDirectory* dir =
            dynamic_cast<TDirectory*>(
                file->Get("SampleFolder")
            );

        if (!dir) {
            std::cerr << "ERROR: SampleFolder not found!"
                      << std::endl;
            file->Close();
            delete file;
            return;
        }

        std::cout << "\n========== "
                  << mcLabels[i]
                  << " ==========" << std::endl;

        for (int j = 0; j < 4; j++) {

            TH1D* hist =
                dynamic_cast<TH1D*>(
                    dir->Get(histNames[j])
                );

            if (!hist) {
                std::cerr << "ERROR: Histogram "
                          << histNames[j]
                          << " not found!" << std::endl;

                file->Close();
                delete file;
                return;
            }

            // Integral including underflow and overflow
            rates[j][i] = hist->Integral(
                0,
                hist->GetNbinsX() + 1
            );

            std::cout << labels[j]
                      << " = "
                      << std::setprecision(8)
                      << rates[j][i]
                      << std::endl;

            // Print individual bins for checking
            for (int bin = 1;
                 bin <= hist->GetNbinsX();
                 bin++) {

                std::cout << "  Bin " << bin
                          << " = "
                          << hist->GetBinContent(bin)
                          << std::endl;
            }
        }

        file->Close();
        delete file;
    }

    // Create canvas
    TCanvas* c = new TCanvas(
        "c",
        "Event rates vs MC size",
        1000,
        750
    );

    // Create graphs
    TGraph* graphs[4];

    for (int j = 0; j < 4; j++) {

        graphs[j] = new TGraph(3, x, rates[j]);

        graphs[j]->SetMarkerStyle(20 + j);
        graphs[j]->SetMarkerSize(1.5);
        graphs[j]->SetMarkerColor(colours[j]);

        graphs[j]->SetLineColor(colours[j]);
        graphs[j]->SetLineWidth(2);
    }

    // Draw first graph
    graphs[0]->SetTitle(
        "Event rates vs MC sample size;"
        "1/N_{MC};"
        "Event rate"
    );

    graphs[0]->Draw("ALP");

    // Draw remaining graphs
    for (int j = 1; j < 4; j++) {
        graphs[j]->Draw("LP SAME");
    }

    // Axis limits
    graphs[0]->GetXaxis()->SetLimits(0.5, 4.5);

    double ymin = 0;
    double ymax = 0;

    for (int j = 0; j < 4; j++) {
        for (int i = 0; i < 3; i++) {

            if (rates[j][i] > ymax)
                ymax = rates[j][i];

            if (rates[j][i] < ymin)
                ymin = rates[j][i];
        }
    }

    graphs[0]->GetYaxis()->SetRangeUser(
        0,
        ymax * 1.2
    );

    // Axis formatting
    graphs[0]->GetXaxis()->SetTitleSize(0.045);
    graphs[0]->GetYaxis()->SetTitleSize(0.045);

    graphs[0]->GetXaxis()->SetLabelSize(0.04);
    graphs[0]->GetYaxis()->SetLabelSize(0.04);

    graphs[0]->GetYaxis()->SetTitleOffset(1.2);

    // Legend
    TLegend* legend = new TLegend(
        0.65, 0.68, 0.88, 0.88
    );

    for (int j = 0; j < 4; j++) {
        legend->AddEntry(
            graphs[j],
            labels[j],
            "lp"
        );
    }

    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->Draw();

    // Grid
    c->SetGrid();

    // Print summary table
    std::cout << "\n========== EVENT RATE SUMMARY =========="
              << std::endl;

    std::cout << std::setw(18) << "Selection"
              << std::setw(16) << "Quarter"
              << std::setw(16) << "Half"
              << std::setw(16) << "Full"
              << std::endl;

    for (int j = 0; j < 4; j++) {

        std::cout << std::setw(18) << labels[j];

        for (int i = 0; i < 3; i++) {
            std::cout << std::setw(16)
                      << rates[j][i];
        }

        std::cout << std::endl;
    }

    // Save plots
    c->SaveAs("Event_Rates_vs_MC_1.pdf");
    c->SaveAs("Event_Rates_vs_MC_1.png");

    std::cout << "\nPlots saved successfully!"
              << std::endl;
}

