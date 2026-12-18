#include <TFile.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TGraph.h>
#include <TProfile.h>
#include <TGeoManager.h>
#include <TStyle.h>
#include "IOTOFBase/GeometryTGeo.h"
#include "MathUtils/Utils.h"
#include "MathUtils/Cartesian.h"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <limits>

void DigitRatePerChipVsEta()
{
    // ==========================================
    // 1. Caricamento della geometria
    // ==========================================

    if (!TGeoManager::Import("../o2sim_geometry.root")) {
        std::cerr << "Errore caricamento geometria!" << std::endl;
        return;
    }

    auto* geom = o2::iotof::GeometryTGeo::Instance();

    geom->fillMatrixCache(
        o2::math_utils::bit2Mask(
            o2::math_utils::TransformType::L2G
        )
    );

    const int nChipsITOF = geom->getITOFNumberOfChips();
    const int firstChip = geom->getIOTOFFirstChipIndex(0);
    const int lastChip = firstChip + nChipsITOF - 1;

    // ==========================================
    // 2. Apertura del file dei rate
    // ==========================================

    TFile* file = TFile::Open("DigitRatePerChipITOF.root");

    if (!file || file->IsZombie()) {
        std::cerr << "Errore apertura file!" << std::endl;
        return;
    }

    TH1D* hRatePerChip = nullptr;

    file->GetObject("hRatePerChip", hRatePerChip);

    if (!hRatePerChip) {
        std::cerr << "Istogramma hRatePerChip non trovato!" << std::endl;
        file->Close();
        return;
    }

    if (hRatePerChip->GetNbinsX() != nChipsITOF) {
        std::cerr << "Numero di bin incompatibile con la geometria!" << std::endl;
        file->Close();
        return;
    }

    // ==========================================
    // 3. Creazione degli istogrammi e del grafico
    // ==========================================

    const int nBinsEta = 100;
    const double etaMin = -3.;
    const double etaMax = 3.;

    TGraph* gRateEta = new TGraph();

    gRateEta->SetName("gRateEta");
    gRateEta->SetTitle(
        "ITOF - Digit rate per chip vs eta;#eta;Digit rate (Hz/chip)"
    );

    TProfile* pRateEta = new TProfile(
        "pRateEta",
        "ITOF - Mean digit rate per chip;#eta;Mean digit rate (Hz/chip)",
        nBinsEta, etaMin, etaMax
    );

    TH1D* hChipsEta = new TH1D(
        "hChipsEta",
        "ITOF - Chips vs eta;#eta;Number of chips",
        nBinsEta, etaMin, etaMax
    );

    pRateEta->SetDirectory(nullptr);
    hChipsEta->SetDirectory(nullptr);

    // ==========================================
    // 4. Loop sui chip ITOF
    // ==========================================

    int point = 0;

    double minEta = std::numeric_limits<double>::infinity();
    double maxEta = -std::numeric_limits<double>::infinity();

    const o2::math_utils::Point3D<float> local(0.f, 0.f, 0.f);

    for (int chipID = firstChip; chipID <= lastChip; ++chipID) {

        // Coordinate globali del chip
        const auto& matrix = geom->getMatrixL2G(chipID);

        const auto global = matrix * local;

        const double x = global.X();
        const double y = global.Y();
        const double z = global.Z();

        // Distanza radiale
        const double r = std::hypot(x, y);

        if (r <= 0.) continue;

        // Calcolo della pseudorapidita'
        const double eta = std::asinh(z / r);

        if (!std::isfinite(eta)) continue;

        // Recupero diretto del bin associato al chip
        const int bin = chipID - firstChip + 1;

        const double rate = hRatePerChip->GetBinContent(bin);

        // Riempimento dei grafici
        gRateEta->SetPoint(point, eta, rate);
        pRateEta->Fill(eta, rate);
        hChipsEta->Fill(eta);

        ++point;

        minEta = std::min(minEta, eta);
        maxEta = std::max(maxEta, eta);

        // Stampa dei primi 10 chip
        if (chipID < firstChip + 10) {

            std::cout << "Chip: " << chipID
                      << " | Bin: " << bin
                      << " | x: " << x
                      << " | y: " << y
                      << " | z: " << z
                      << " | eta: " << eta
                      << " | rate: " << rate
                      << " Hz" << std::endl;
        }
    }

    // ==========================================
    // 5. Controllo dei risultati
    // ==========================================

    std::cout << "\n===== RISULTATI =====" << std::endl;
    std::cout << "Numero chip ITOF: " << nChipsITOF << std::endl;
    std::cout << "Numero chip analizzati: " << point << std::endl;
    std::cout << "Eta minima: " << minEta << std::endl;
    std::cout << "Eta massima: " << maxEta << std::endl;
    std::cout << "=====================" << std::endl;

    if (point == 0 || std::abs(maxEta - minEta) < 1.e-6) {
        std::cerr << "Errore: coordinate geometriche non valide!" << std::endl;
        file->Close();
        return;
    }

    // ==========================================
    // 6. Grafico del rate per chip vs eta
    // ==========================================

    gStyle->SetOptStat(0);

    TCanvas* c1 = new TCanvas(
        "cRateEta", "Digit rate per chip vs eta", 1000, 700
    );

    c1->SetGrid();

    gRateEta->SetMarkerStyle(20);
    gRateEta->SetMarkerSize(0.5);
    gRateEta->SetMarkerColor(kBlue + 1);
    gRateEta->SetMinimum(0.);

    gRateEta->Draw("AP");

    c1->SaveAs("DigitRatePerChipVsEta.pdf");

    // ==========================================
    // 7. Profilo del rate medio vs eta
    // ==========================================

    TCanvas* c2 = new TCanvas(
        "cMeanRateEta", "Mean digit rate vs eta", 1000, 700
    );

    c2->SetGrid();

    pRateEta->SetMarkerStyle(20);
    pRateEta->SetMarkerColor(kRed + 1);
    pRateEta->SetLineColor(kRed + 1);
    pRateEta->SetMinimum(0.);

    pRateEta->Draw("E1");

    c2->SaveAs("MeanDigitRatePerChipVsEta.pdf");

    // ==========================================
    // 8. Distribuzione dei chip vs eta
    // ==========================================

    TCanvas* c3 = new TCanvas(
        "cChipsEta", "Chips vs eta", 1000, 700
    );

    c3->SetGrid();

    hChipsEta->SetLineColor(kBlue + 1);
    hChipsEta->SetFillColor(kBlue - 9);

    hChipsEta->Draw("HIST");

    c3->SaveAs("ChipsVsEta.pdf");

    // ==========================================
    // 9. Salvataggio dei risultati
    // ==========================================

    TFile output("DigitRatePerChipVsEta.root", "RECREATE");

    gRateEta->Write();
    pRateEta->Write();
    hChipsEta->Write();

    output.Close();
    file->Close();
}