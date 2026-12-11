
#include <TFile.h>
#include <TDirectory.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TAxis.h>
#include <TStyle.h>
#include <iostream>

void plot_min_llh_vs_mc_3()
{
    gStyle->SetOptStat(0);

    // Four Quarter MC files
    const char* quarterFiles[4] = {
        "DuneEventRates_4RecoY_quarter1_wrong.root",
        "DuneEventRates_4RecoY_quarter2_wrong.root",
        "DuneEventRates_4RecoY_quarter3_wrong.root",
        "DuneEventRates_4RecoY_quarter4_wrong.root"
    };

    // Two Half MC files
    const char* halfFiles[2] = {
        "DuneEventRates_4RecoY_halfA_wrong.root",
        "DuneEventRates_4RecoY_halfB_wrong.root"
    };

    // Full MC file
    const char* fullFile =
        "DuneEventRates_4RecoY_full_wrong.root";

    const char* labels[4] = {
        "Quarter MC",
        "Half MC",
        "Full MC",
        "Infinite MC"
    };

    // X-axis:
    // 0 = Infinite MC
    // 1 = Full MC
    // 2 = Half MC
    // 4 = Quarter MC

    double x[4] = {4, 2, 1, 0};
    double y[4] = {0, 0, 0, 0};

    const char* histName = "delm2_23_sam";

    // Function to extract minimum LLH from a ROOT file
    auto getMinimumLLH = [&](const char* filename) -> double {

        TFile* file = TFile::Open(filename, "READ");

        if (!file || file->IsZombie()) {
            std::cerr << "ERROR: Cannot open "
                      << filename << std::endl;

            if (file) delete file;
            return -1;
        }

        TDirectory* dir =
            dynamic_cast<TDirectory*>(
                file->Get("Sample_LLH")
            );

        if (!dir) {
            std::cerr << "ERROR: Sample_LLH not found in "
                      << filename << std::endl;

            file->Close();
            delete file;
            return -1;
        }

        TH1D* hist =
            dynamic_cast<TH1D*>(dir->Get(histName));

        if (!hist) {
            std::cerr << "ERROR: Histogram "
                      << histName << " not found in "
                      << filename << std::endl;

            file->Close();
            delete file;
            return -1;
        }

        double minimum = hist->GetMinimum();

        file->Close();
        delete file;

        return minimum;
    };


    double quarterSum = 0;

    std::cout << "\n===== QUARTER MC =====" << std::endl;

    for (int i = 0; i < 4; i++) {

        double minimum = getMinimumLLH(quarterFiles[i]);

        if (minimum < 0) return;

        quarterSum += minimum;

        std::cout << quarterFiles[i]
                  << " : Minimum LLH = "
                  << minimum << std::endl;
    }

    y[0] = quarterSum / 4.0;

    std::cout << "Mean Quarter MC LLH = "
              << y[0] << std::endl;


    double halfA = getMinimumLLH(halfFiles[0]);

    if (halfA < 0) return;

    double halfB = getMinimumLLH(halfFiles[1]);

    if (halfB < 0) return;

    y[1] = (halfA + halfB) / 2.0;

    std::cout << "\n===== HALF MC =====" << std::endl;

    std::cout << "Half A LLH = " << halfA << std::endl;
    std::cout << "Half B LLH = " << halfB << std::endl;

    std::cout << "Mean Half MC LLH = "
              << y[1] << std::endl;
	      
    y[2] = getMinimumLLH(fullFile);

    if (y[2] < 0) return;

    std::cout << "\n===== FULL MC =====" << std::endl;

    std::cout << "Full MC LLH = "
              << y[2] << std::endl;


    // Delta chi2(infinity) =
    // 2 * Delta chi2(full)
    // - mean(Delta chi2(half A), Delta chi2(half B))

    y[3] = 2.0 * y[2] - y[1];

    std::cout << "\n===== INFINITE MC =====" << std::endl;

    std::cout << "Infinite MC extrapolated value = "
              << y[3] << std::endl;


    TCanvas* c = new TCanvas(
        "c",
        "Minimum LLH vs MC sample size",
        900,
        700
    );


    
    TGraph* graph = new TGraph(4, x, y);

    graph->SetTitle(
        "Minimum LLH vs MC sample size;"
        "MC sample size;"
        "Mean Minimum LLH for #Delta m^{2}_{32}"
    );

    // Dashed blue connecting line
    graph->SetLineColor(kBlue);
    graph->SetLineWidth(2);
    graph->SetLineStyle(2);

    // Blue markers
    graph->SetMarkerStyle(20);
    graph->SetMarkerSize(1.8);
    graph->SetMarkerColor(kBlue);

    // Axis limits
    graph->GetXaxis()->SetLimits(-0.5, 4.5);

    // Draw axes and dashed line only
    graph->Draw("AL");

    double x_finite[3] = {4, 2, 1};
    double y_finite[3] = {y[0], y[1], y[2]};

    TGraph* finite_points =
        new TGraph(3, x_finite, y_finite);

    finite_points->SetMarkerStyle(20);
    finite_points->SetMarkerSize(1.8);
    finite_points->SetMarkerColor(kBlue);

    finite_points->Draw("P SAME");

    TGraph* infinite_point =
        new TGraph(1, &x[3], &y[3]);

    infinite_point->SetMarkerStyle(5);
    infinite_point->SetMarkerSize(2.0);
    infinite_point->SetMarkerColor(kBlue);

    infinite_point->Draw("P SAME");

    graph->GetYaxis()->SetRangeUser(0, 4.0);

    // Restore custom X-axis labels
    graph->GetXaxis()->SetNdivisions(505);

    graph->GetXaxis()->ChangeLabel(
        1, -1, -1, -1, -1, -1, "0 (Infinite)"
    );

    graph->GetXaxis()->ChangeLabel(
        2, -1, -1, -1, -1, -1, "1 (Full)"
    );

    graph->GetXaxis()->ChangeLabel(
        3, -1, -1, -1, -1, -1, "2 (Half)"
    );

    graph->GetXaxis()->ChangeLabel(
        5, -1, -1, -1, -1, -1, "4 (Quarter)"
    );

    // Grid lines
    c->SetGrid();

    // Axis formatting
    graph->GetXaxis()->SetTitleSize(0.045);
    graph->GetYaxis()->SetTitleSize(0.045);

    graph->GetXaxis()->SetLabelSize(0.035);
    graph->GetYaxis()->SetLabelSize(0.04);

    graph->GetYaxis()->SetTitleOffset(1.2);


    c->SaveAs("Minimum_LLH_delm2_23_vs_MC_new.pdf");
    c->SaveAs("Minimum_LLH_delm2_23_vs_MC.png");


    std::cout << "\n========== RESULTS =========="
              << std::endl;

    for (int i = 0; i < 4; i++) {

        std::cout << labels[i]
                  << " : " << y[i] << std::endl;
    }

    std::cout << "\nPlots saved successfully!"
              << std::endl;
}

