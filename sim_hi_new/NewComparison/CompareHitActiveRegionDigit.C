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

void CompareHitActiveRegionDigit()
{
    // Apro i risultati gia calcolati.
    TFile* fHits = TFile::Open("../HitRate/HitRateDensityVsEta.root");
    TFile* fActive = TFile::Open("../Results_HitInActiveRegion/HitInActiveRegionRateITOF.root");
    TFile* fStandard = TFile::Open("../Results_mask_standard/DigitRateDensityVsEta.root");
    if (!fHits || fHits->IsZombie() || !fActive || fActive->IsZombie() ||
        !fStandard || fStandard->IsZombie()) {
        std::cerr << "Errore apertura file ROOT\n"; return;
    }
    TGraphErrors* gHits = nullptr;
    TGraphErrors* gActive = nullptr;
    TGraphErrors* gStandard = nullptr;
    fHits->GetObject("gMeanHitDensityEta", gHits);
    fActive->GetObject("gMeanDensityEta", gActive);
    fStandard->GetObject("gMeanDensityEta", gStandard);
    if (!gHits || !gActive || !gStandard) {
        std::cerr << "Grafico non trovato\n"; return;
    }
    // Ordino e verifico la corrispondenza dei punti in eta.
    gHits->Sort(); gActive->Sort(); gStandard->Sort();
    int n = gHits->GetN();
    if (n != 84 || gActive->GetN() != n || gStandard->GetN() != n) {
        std::cerr << "Numero punti non coerente\n"; return;
    }
    TGraphErrors* rActive = new TGraphErrors();
    TGraphErrors* rStandard = new TGraphErrors();
    rActive->SetName("gActiveOverHit");
    rStandard->SetName("gStandardOverHit");
    double ymax = 0., ratioMax = 1.;
    for (int i=0; i<n; ++i) {
        double x,h,xa,a,xs,s;
        gHits->GetPoint(i,x,h);
        gActive->GetPoint(i,xa,a);
        gStandard->GetPoint(i,xs,s);
        if (!std::isfinite(x) || !std::isfinite(xa) || !std::isfinite(xs) ||
            !std::isfinite(h) || !std::isfinite(a) || !std::isfinite(s) ||
            std::abs(x-xa)>1e-5 || std::abs(x-xs)>1e-5 || h<=0 || a<0 || s<0) {
            std::cerr << "Punti non confrontabili: " << i << '\n'; return;
        }
        ymax = std::max({ymax,h+gHits->GetErrorY(i),a+gActive->GetErrorY(i),s+gStandard->GetErrorY(i)});
        // Rapporti delle medie; nessun errore propagato senza covarianze.
        rActive->SetPoint(i,x,a/h);
        rStandard->SetPoint(i,x,s/h);
        ratioMax = std::max({ratioMax,a/h,s/h});
    }
    gHits->SetName("gHits"); gActive->SetName("gActive"); gStandard->SetName("gStandard");
    gHits->SetMarkerColor(kGreen+2); gHits->SetLineColor(kGreen+2);
    gActive->SetMarkerColor(kRed); gActive->SetLineColor(kRed);
    gStandard->SetMarkerColor(kBlue); gStandard->SetLineColor(kBlue);
    for (auto* g : {gHits,gActive,gStandard}) {g->SetMarkerStyle(20); g->SetMarkerSize(.9);}
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    TCanvas* c = new TCanvas("cDensity","Comparison",1150,800);
    c->SetLeftMargin(.15); c->SetTicks(1,1);
    c->DrawFrame(-2.,0.,2.,1.5*ymax,";#eta_{chip};Mean signal rate (Hz/cm^{2})");
    gHits->Draw("P SAME"); gActive->Draw("P SAME"); gStandard->Draw("P SAME");
    TLegend* l = new TLegend(.52,.15,.89,.34);
    l->SetBorderSize(0); l->SetFillStyle(0);
    l->AddEntry(gHits,"Hit","pe"); l->AddEntry(gActive,"Hit in active region","pe"); l->AddEntry(gStandard,"Digit standard","pe"); l->Draw();
    // Label comune: detector e energia verificata nel simlog.
    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(.035);
    latex.DrawLatex(.18,.87,"ALICE 3 - ITOF");
    latex.DrawLatex(.18,.82,"Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");
    c->SaveAs("CompareHitActiveRegionDigitVsEta.pdf");
    TCanvas* cr = new TCanvas("cRatio","Ratios",1150,800);
    cr->SetLeftMargin(.15); cr->SetTicks(1,1); cr->SetGridy();
    cr->DrawFrame(-2.,0.,2.,1.5*ratioMax,";#eta_{chip};Ratio to hit rate");
    rActive->SetMarkerColor(kRed); rActive->SetMarkerStyle(20);
    rStandard->SetMarkerColor(kBlue); rStandard->SetMarkerStyle(20);
    // Riferimento: rapporto unitario.
    TLine* unity = new TLine(-2.,1.,2.,1.);
    unity->SetLineStyle(2);
    unity->Draw();
    rActive->Draw("P SAME"); rStandard->Draw("P SAME");
    TLegend* lr = new TLegend(.48,.15,.89,.29);
    lr->SetBorderSize(0); lr->SetFillStyle(0);
    lr->AddEntry(rActive,"Hit in active region / Hit","p"); lr->AddEntry(rStandard,"Digit standard / Hit","p"); lr->Draw();
    latex.DrawLatex(.18,.87,"ALICE 3 - ITOF");
    latex.DrawLatex(.18,.82,"Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");
    cr->SaveAs("CompareHitActiveRegionDigitRatiosVsEta.pdf");
    TFile out("CompareHitActiveRegionDigit.root","RECREATE");
    if (out.IsZombie()) return;
    gHits->Write(); gActive->Write(); gStandard->Write();
    rActive->Write(); rStandard->Write();
    c->Write(); cr->Write();
    out.Close();
    fHits->Close(); fActive->Close(); fStandard->Close();
    std::cout << "Confronto completato: " << n << " punti\n";
}
