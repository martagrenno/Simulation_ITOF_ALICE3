#include <TFile.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TH1F.h>
#include <TAxis.h>
#include <TPad.h>
#include <TStyle.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

void CompareDigitClusterVsEta()
{
    const int nConfigs = 4;
    const char* names[nConfigs] = {
        "Standard", "Mask0", "TDCBusy0", "StandardSteps"
    };
    const char* labels[nConfigs] = {
        "Standard", "Masking window = 0",
        "TDC busy time = 0", "Standard steps, others = 0"
    };
    const int colors[nConfigs] = {kBlue+1, kOrange+7, kMagenta+2, kRed+1};

    // Leggo i grafici prodotti dalla macro ClusterRateVsEta
    TFile file("ClusterRateVsEta.root", "READ");
    if (file.IsZombie()) return;

    TGraphErrors* gCluster[nConfigs] = {};
    TGraphErrors* gDigit[nConfigs] = {};
    TGraphErrors* ratio[nConfigs] = {};
    double ymax = 0., ratioMax = 1.;

    for (int k = 0; k < nConfigs; ++k) {
        file.GetObject((std::string("gCluster")+names[k]).c_str(), gCluster[k]);
        file.GetObject((std::string("gDigit")+names[k]).c_str(), gDigit[k]);
        if (!gCluster[k] || !gDigit[k] ||
            gCluster[k]->GetN() != 84 || gDigit[k]->GetN() != 84) {
            std::cerr << "Grafici mancanti o non coerenti: " << names[k] << '\n';
            return;
        }

        ratio[k] = new TGraphErrors();
        ratio[k]->SetName((std::string("gClusterOverDigit")+names[k]).c_str());
        ratio[k]->SetMarkerStyle(20);
        ratio[k]->SetMarkerSize(.9);
        ratio[k]->SetMarkerColor(colors[k]);
        ratio[k]->SetLineColor(colors[k]);

        // Rapporto fra cluster e digit della stessa configurazione
        for (int i = 0; i < gCluster[k]->GetN(); ++i) {
            double xc, c, xd, d;
            gCluster[k]->GetPoint(i, xc, c);
            gDigit[k]->GetPoint(i, xd, d);
            if (!std::isfinite(xc) || !std::isfinite(xd) ||
                !std::isfinite(c) || !std::isfinite(d) ||
                std::abs(xc-xd) > 1.e-5 || c < 0. || d < 0.) {
                std::cerr << "Punti non confrontabili\n";
                return;
            }
            ymax = std::max({ymax, c+gCluster[k]->GetErrorY(i),
                                   d+gDigit[k]->GetErrorY(i)});
            if (d > 0.) {
                ratio[k]->SetPoint(ratio[k]->GetN(), xc, c/d);
                ratioMax = std::max(ratioMax, c/d);
            }
        }
        gCluster[k]->SetMarkerStyle(20);
        gCluster[k]->SetMarkerSize(.75);
        gDigit[k]->SetMarkerStyle(24);
        gDigit[k]->SetMarkerSize(.9);
    }

    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Quattro confronti separati: stessi assi e stessa scala Y
    TCanvas* c = new TCanvas("cDigitCluster", "Digit vs cluster", 1400, 1000);
    c->Divide(2,2);
    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(.038);

    for (int k = 0; k < nConfigs; ++k) {
        c->cd(k+1);
        gPad->SetLeftMargin(.15);
        gPad->SetBottomMargin(.13);
        gPad->SetTicks(1,1);
        TH1F* frame = gPad->DrawFrame(-2.,0.,2.,std::max(1.,1.5*ymax),
                         ";#eta_{chip};Mean signal rate (Hz/cm^{2})");
        frame->GetYaxis()->SetTitleOffset(1.45);

        gDigit[k]->Draw("P SAME");
        gCluster[k]->Draw("P SAME");

        TLegend* leg = new TLegend(.59,.15,.87,.28);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(gDigit[k], "Digit", "pe");
        leg->AddEntry(gCluster[k], "Cluster", "pe");
        leg->Draw();

        latex.DrawLatex(.18,.87,"ALICE 3 - ITOF");
        latex.DrawLatex(.18,.82,"Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");
        latex.DrawLatex(.18,.77,labels[k]);
    }
    c->SaveAs("CompareDigitClusterVsEta.pdf");

    // Rapporti Cluster/Digit sovrapposti
    TCanvas* cr = new TCanvas("cClusterRatio", "Cluster / digit", 1150, 800);
    cr->SetLeftMargin(.15);
    cr->SetTicks(1,1);
    cr->SetGridy();
    cr->DrawFrame(-2.,0.,2.,1.5*ratioMax,
                  ";#eta_{chip};Cluster rate / Digit rate");

    TLine* unity = new TLine(-2.,1.,2.,1.);
    unity->SetLineStyle(2);
    unity->Draw();

    TLegend* leg = new TLegend(.48,.13,.89,.35);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(.032);

    for (int k = 0; k < nConfigs; ++k) {
        ratio[k]->Draw("P SAME");
        leg->AddEntry(ratio[k], labels[k], "p");
    }
    leg->Draw();
    latex.SetTextSize(.035);
    latex.DrawLatex(.18,.87,"ALICE 3 - ITOF");
    latex.DrawLatex(.18,.82,"Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");
    cr->SaveAs("ClusterOverDigitVsEta.pdf");

    TFile out("CompareDigitClusterVsEta.root", "RECREATE");
    if (out.IsZombie()) return;
    for (int k = 0; k < nConfigs; ++k) ratio[k]->Write();
    c->Write();
    cr->Write();
    out.Close();
    file.Close();
}
