#include <TFile.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TH1F.h>

#include <iostream>
#include <algorithm>

void CompareMaskingWindow()
{
    // Apro i file
    TFile* fileStandard = TFile::Open(
        "../Results_1kHz_mask_standard/DigitRateDensityVsEta.root"
    );

    TFile* fileMask0 = TFile::Open(
        "../Results_1kHz_mask_0/DigitRateDensityVsEta.root"
    );

    if (!fileStandard || fileStandard->IsZombie() ||
        !fileMask0 || fileMask0->IsZombie()) {
        std::cout << "Errore apertura file" << std::endl;
        return;
    }

    // Recupero i grafici
    TGraphErrors* gStandard = nullptr;
    TGraphErrors* gMask0 = nullptr;

    fileStandard->GetObject("gMeanDensityEta", gStandard);
    fileMask0->GetObject("gMeanDensityEta", gMask0);

    if (!gStandard || !gMask0) {
        std::cout << "Grafici non trovati" << std::endl;
        return;
    }

    // Trovo il massimo per l'asse Y
    double yMax = 0.;

    for (int i = 0; i < gStandard->GetN(); i++) {

        double x, y;
        gStandard->GetPoint(i, x, y);

        yMax = std::max(yMax, y + gStandard->GetErrorY(i));
    }

    for (int i = 0; i < gMask0->GetN(); i++) {

        double x, y;
        gMask0->GetPoint(i, x, y);

        yMax = std::max(yMax, y + gMask0->GetErrorY(i));
    }

    // Impostazioni grafiche
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    gStandard->SetMarkerStyle(20);
    gStandard->SetMarkerSize(0.9);
    gStandard->SetMarkerColor(kBlue);
    gStandard->SetLineColor(kBlue);

    gMask0->SetMarkerStyle(21);
    gMask0->SetMarkerSize(0.9);
    gMask0->SetMarkerColor(kRed);
    gMask0->SetLineColor(kRed);

    // Creo il canvas
    TCanvas* c1 = new TCanvas(
        "cCompareMasking",
        "Compare masking window",
        1150, 800
    );

    c1->SetLeftMargin(0.15);
    c1->SetBottomMargin(0.12);
    c1->SetTicks(1, 1);

    // Imposto gli assi
    TH1F* frame = c1->DrawFrame(
        -2., 0., 2., 1.5 * yMax
    );

    frame->GetXaxis()->SetTitle("#eta_{chip}");

    frame->GetYaxis()->SetTitle(
        "Mean digit rate (Hz/cm^{2})"
    );

    frame->GetYaxis()->SetTitleOffset(1.5);

    // Disegno i grafici
    gStandard->Draw("P SAME");
    gMask0->Draw("P SAME");

    // Legenda
    TLegend* leg = new TLegend(
        0.55, 0.18, 0.89, 0.30
    );

    leg->SetBorderSize(0);
    leg->SetFillStyle(0);

    leg->AddEntry(gStandard, "Digit standard", "pe");
    leg->AddEntry(gMask0, "Masking window = 0", "pe");

    leg->Draw();

    // Informazioni sulla simulazione
    TLatex latex;

    latex.SetNDC();
    latex.SetTextFont(42);
    latex.SetTextSize(0.035);

    latex.DrawLatex(0.18, 0.87, "ALICE 3 - ITOF");
    latex.DrawLatex(0.18, 0.82, "Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");
    latex.DrawLatex(0.18, 0.77, "Interaction rate = 1 kHz");

    // Salvo il grafico
    c1->SaveAs("CompareMaskingWindow1kHz.pdf");

    TFile output("CompareMaskingWindow1kHz.root", "RECREATE");

    gStandard->Write("gStandard");
    gMask0->Write("gMask0");
    c1->Write();

    output.Close();

    fileStandard->Close();
    fileMask0->Close();
}