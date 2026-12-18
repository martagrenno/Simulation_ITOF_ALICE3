#include <TFile.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TH1F.h>

#include <iostream>
#include <algorithm>

void CompareMaskingWindow()
{
    // Apro i tre file ROOT
    TFile* fileStandard = TFile::Open(
        "Results_mask_standard/DigitRateDensityVsEta.root"
    );

    TFile* fileMask0 = TFile::Open(
        "DigitRateDensityVsEta.root"
    );

    TFile* fileHit = TFile::Open(
        "HitRateDensityVsEta.root"
    );

    // Recupero i tre grafici
    TGraphErrors* gStandard = nullptr;
    TGraphErrors* gMask0 = nullptr;
    TGraphErrors* gHit = nullptr;

    fileStandard->GetObject( "gMeanDensityEta", gStandard );

    fileMask0->GetObject(
        "gMeanDensityEta", gMask0
    );

    fileHit->GetObject(
        "gMeanHitDensityEta", gHit
    );

    if (!gStandard || !gMask0 || !gHit) {
        std::cerr << "Grafici non trovati!" << std::endl;
        return;
    }

    // Calcolo il massimo dei tre grafici
    double yMax = 0.;

    for (int i = 0; i < gStandard->GetN(); i++) {

        double x, y;
        gStandard->GetPoint(i, x, y);

        yMax = std::max(
            yMax, y + gStandard->GetErrorY(i)
        );
    }

    for (int i = 0; i < gMask0->GetN(); i++) {

        double x, y;
        gMask0->GetPoint(i, x, y);

        yMax = std::max(
            yMax, y + gMask0->GetErrorY(i)
        );
    }

    for (int i = 0; i < gHit->GetN(); i++) {

        double x, y;
        gHit->GetPoint(i, x, y);

        yMax = std::max(
            yMax, y + gHit->GetErrorY(i)
        );
    }

    // Aggiungo un margine del 10%
    yMax *= 1.10;

    // Impostazioni grafiche
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Digit rate con masking standard
    gStandard->SetMarkerStyle(20);
    gStandard->SetMarkerSize(0.9);
    gStandard->SetMarkerColor(kBlue + 1);
    gStandard->SetLineColor(kBlue + 1);

    // Digit rate senza masking
    gMask0->SetMarkerStyle(21);
    gMask0->SetMarkerSize(0.9);
    gMask0->SetMarkerColor(kRed + 1);
    gMask0->SetLineColor(kRed + 1);

    // Hit rate
    gHit->SetMarkerStyle(22);
    gHit->SetMarkerSize(0.9);
    gHit->SetMarkerColor(kGreen + 2);
    gHit->SetLineColor(kGreen + 2);

    // Creo il canvas
    TCanvas* c1 = new TCanvas(
        "cCompareHitDigit",
        "Hit and digit rate",
        1000, 700
    );

    c1->SetGrid();

    c1->SetLeftMargin(0.13);
    c1->SetRightMargin(0.05);
    c1->SetBottomMargin(0.12);

    // Definisco gli assi
    TH1F* frame = c1->DrawFrame(
        -2., 0., 2., yMax
    );

    frame->GetXaxis()->SetTitle("#eta");

    frame->GetYaxis()->SetTitle(
        "Mean rate (Hz/cm^{2})"
    );

    frame->GetXaxis()->SetTitleSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.045);

    frame->GetXaxis()->SetLabelSize(0.04);
    frame->GetYaxis()->SetLabelSize(0.04);

    frame->GetYaxis()->SetTitleOffset(1.3);

    // Sovrappongo i tre grafici
    gStandard->Draw("P SAME");
    gMask0->Draw("P SAME");
    gHit->Draw("P SAME");

    // Aggiungo la legenda
    TLegend* leg = new TLegend(
        0.48, 0.17,
        0.91, 0.37
    );

    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);

    leg->AddEntry(
        gStandard,
        "Digit rate - Masking standard",
        "lep"
    );

    leg->AddEntry(
        gMask0,
        "Digit rate - Masking window = 0",
        "lep"
    );

    leg->AddEntry(
        gHit,
        "Hit rate",
        "lep"
    );

    leg->Draw();

    c1->Modified();
    c1->Update();

    // Salvo il grafico
    c1->SaveAs("CompareHitDigitRate.pdf");

    // Salvo i risultati nel file ROOT
    TFile output("CompareHitDigitRate.root", "RECREATE");

    if (!output.IsZombie()) {

        gStandard->Write("gMaskStandard");
        gMask0->Write("gMask0");
        gHit->Write("gHitRate");

        c1->Write();

        output.Close();
    }

    fileStandard->Close();
    fileMask0->Close();
    fileHit->Close();

    
}