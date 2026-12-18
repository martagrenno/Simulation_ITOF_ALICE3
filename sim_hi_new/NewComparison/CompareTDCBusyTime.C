#include <TFile.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TH1D.h>
#include <TStyle.h>
#include <algorithm>
#include <cmath>
#include <iostream>

void CompareTDCBusyTime()
{
    // Apro i risultati gia calcolati
    TFile* fHits = TFile::Open("../HitRate/HitRateDensityVsEta.root");
    TFile* fActive = TFile::Open("../Results_HitInActiveRegion/HitInActiveRegionRateITOF.root");
    TFile* fStandard = TFile::Open("../Results_mask_standard/DigitRateDensityVsEta.root");
    TFile* fBusy0 = TFile::Open("../Results_TDCBusy0/DigitRateDensityVsEta.root");

    if (!fHits || fHits->IsZombie() || !fActive || fActive->IsZombie() ||
        !fStandard || fStandard->IsZombie() || !fBusy0 || fBusy0->IsZombie()) {
        std::cerr << "Errore apertura file ROOT\n";
        return;
    }

    TGraphErrors* gHits = nullptr;
    TGraphErrors* gActive = nullptr;
    TGraphErrors* gStandard = nullptr;
    TGraphErrors* gBusy0 = nullptr;

    fHits->GetObject("gMeanHitDensityEta", gHits);
    fActive->GetObject("gMeanDensityEta", gActive);
    fStandard->GetObject("gMeanDensityEta", gStandard);
    fBusy0->GetObject("gMeanDensityEta", gBusy0);

    if (!gHits || !gActive || !gStandard || !gBusy0) {
        std::cerr << "Grafico non trovato\n";
        return;
    }

    // Ordino i punti in eta
    gHits->Sort();
    gActive->Sort();
    gStandard->Sort();
    gBusy0->Sort();

    int n = gHits->GetN();

    if (n != 84 || gActive->GetN() != n ||
        gStandard->GetN() != n || gBusy0->GetN() != n) {
        std::cerr << "Numero punti non coerente\n";
        return;
    }

    TGraphErrors* rActive = new TGraphErrors();
    TGraphErrors* rStandard = new TGraphErrors();
    TGraphErrors* rBusy0 = new TGraphErrors();
    TGraphErrors* rBusyStandard = new TGraphErrors();

    rActive->SetName("gActiveOverHit");
    rStandard->SetName("gStandardOverHit");
    rBusy0->SetName("gBusy0OverHit");
    rBusyStandard->SetName("gBusy0OverStandard");

    double ymax = 0., ratioMax = 1., busyMax = 1.;

    // Calcolo dei rapporti
    for (int i = 0; i < n; ++i) {

        double x, h, xa, a, xs, s, xb, b;

        gHits->GetPoint(i, x, h);
        gActive->GetPoint(i, xa, a);
        gStandard->GetPoint(i, xs, s);
        gBusy0->GetPoint(i, xb, b);

        if (!std::isfinite(x) || !std::isfinite(xa) ||
            !std::isfinite(xs) || !std::isfinite(xb) ||
            !std::isfinite(h) || !std::isfinite(a) ||
            !std::isfinite(s) || !std::isfinite(b) ||
            std::abs(x-xa) > 1e-5 || std::abs(x-xs) > 1e-5 ||
            std::abs(x-xb) > 1e-5 || h <= 0 ||
            a < 0 || s < 0 || b < 0) {
            std::cerr << "Punti non confrontabili: " << i << '\n';
            return;
        }

        ymax = std::max({
            ymax,
            h + gHits->GetErrorY(i),
            a + gActive->GetErrorY(i),
            s + gStandard->GetErrorY(i),
            b + gBusy0->GetErrorY(i)
        });

        // Rapporti rispetto alle hit
        rActive->SetPoint(i, x, a/h);
        rStandard->SetPoint(i, x, s/h);
        rBusy0->SetPoint(i, x, b/h);

        ratioMax = std::max({ratioMax, a/h, s/h, b/h});

        // Rapporto rispetto ai digit standard
        if (s > 0) {
            rBusyStandard->SetPoint(rBusyStandard->GetN(), x, b/s);
            busyMax = std::max(busyMax, b/s);
        }
    }

    // Colori e simboli
    gHits->SetName("gHits");
    gActive->SetName("gActive");
    gStandard->SetName("gStandard");
    gBusy0->SetName("gBusy0");

    gHits->SetMarkerColor(kGreen+2);
    gHits->SetLineColor(kGreen+2);

    gActive->SetMarkerColor(kRed);
    gActive->SetLineColor(kRed);

    gStandard->SetMarkerColor(kBlue);
    gStandard->SetLineColor(kBlue);

    gBusy0->SetMarkerColor(kMagenta+2);
    gBusy0->SetLineColor(kMagenta+2);

    for (auto* g : {gHits, gActive, gStandard, gBusy0}) {
        g->SetMarkerStyle(20);
        g->SetMarkerSize(.9);
    }

    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Confronto delle quattro distribuzioni
    TCanvas* c = new TCanvas("cDensity", "Comparison", 1150, 800);
    c->SetLeftMargin(.15);
    c->SetTicks(1,1);

    c->DrawFrame(-2., 0., 2., 1.5*ymax,
                 ";#eta_{chip};Mean signal rate (Hz/cm^{2})");

    gHits->Draw("P SAME");
    gActive->Draw("P SAME");
    gStandard->Draw("P SAME");
    gBusy0->Draw("P SAME");

    TLegend* l = new TLegend(.48, .13, .89, .36);
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextSize(.032);
    l->AddEntry(gHits, "Hit", "pe");
    l->AddEntry(gActive, "Hit in active region", "pe");
    l->AddEntry(gStandard, "Digit standard", "pe");
    l->AddEntry(gBusy0, "Digit (TDC busy time = 0)", "pe");
    l->Draw();

    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(.035);
    latex.DrawLatex(.18, .87, "ALICE 3 - ITOF");
    latex.DrawLatex(.18, .82, "Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");

    c->SaveAs("CompareTDCBusyTimeVsEta.pdf");

    // Rapporti rispetto alle hit
    TCanvas* cr = new TCanvas("cRatio", "Ratios", 1150, 800);
    cr->SetLeftMargin(.15);
    cr->SetTicks(1,1);
    cr->SetGridy();

    cr->DrawFrame(-2., 0., 2., 1.5*ratioMax,
                  ";#eta_{chip};Ratio to hit rate");

    rActive->SetMarkerColor(kRed);
    rStandard->SetMarkerColor(kBlue);
    rBusy0->SetMarkerColor(kMagenta+2);

    for (auto* g : {rActive, rStandard, rBusy0}) {
        g->SetMarkerStyle(20);
        g->SetMarkerSize(.9);
    }

    TLine* unity = new TLine(-2., 1., 2., 1.);
    unity->SetLineStyle(2);
    unity->Draw();

    rActive->Draw("P SAME");
    rStandard->Draw("P SAME");
    rBusy0->Draw("P SAME");

    TLegend* lr = new TLegend(.44, .13, .89, .32);
    lr->SetBorderSize(0);
    lr->SetFillStyle(0);
    lr->SetTextSize(.032);
    lr->AddEntry(rActive, "Hit in active region / Hit", "p");
    lr->AddEntry(rStandard, "Digit standard / Hit", "p");
    lr->AddEntry(rBusy0, "Digit (TDC busy time = 0) / Hit", "p");
    lr->Draw();

    latex.DrawLatex(.18, .87, "ALICE 3 - ITOF");
    latex.DrawLatex(.18, .82, "Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");

    cr->SaveAs("CompareTDCBusyTimeRatiosVsEta.pdf");

    // Rapporto tra digit senza busy time e digit standard
    TCanvas* cb = new TCanvas("cBusyRatio", "TDC busy time", 1150, 800);
    cb->SetLeftMargin(.15);
    cb->SetTicks(1,1);
    cb->SetGridy();

    cb->DrawFrame(-2., 0., 2., 1.5*busyMax,
                  ";#eta_{chip};Digit (TDC busy time = 0) / Digit standard");

    TLine* unityBusy = new TLine(-2., 1., 2., 1.);
    unityBusy->SetLineStyle(2);
    unityBusy->Draw();

    rBusyStandard->SetMarkerStyle(20);
    rBusyStandard->SetMarkerSize(.9);
    rBusyStandard->SetMarkerColor(kMagenta+2);
    rBusyStandard->Draw("P SAME");

    latex.DrawLatex(.18, .87, "ALICE 3 - ITOF");
    latex.DrawLatex(.18, .82, "Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");

    cb->SaveAs("TDCBusy0OverStandardVsEta.pdf");

    // Salvo i risultati
    TFile out("CompareTDCBusyTime.root", "RECREATE");
    if (out.IsZombie()) return;

    gHits->Write();
    gActive->Write();
    gStandard->Write();
    gBusy0->Write();

    rActive->Write();
    rStandard->Write();
    rBusy0->Write();
    rBusyStandard->Write();

    c->Write();
    cr->Write();
    cb->Write();

    out.Close();

    fHits->Close();
    fActive->Close();
    fStandard->Close();
    fBusy0->Close();

    std::cout << "Confronto completato: " << n << " punti\n";
    std::cout << "Punti del rapporto Busy0 / Standard: "
              << rBusyStandard->GetN() << '\n';
}
