#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TStyle.h>
#include <TGeoManager.h>

#include "DataFormatsIOTOF/Digit.h"
#include "IOTOFBase/GeometryTGeo.h"
#include "SimulationDataFormat/DigitizationContext.h"

#include <iostream>
#include <vector>

void DigitRatePerChipITOF()
{
    // ==========================================
    // 1. Parametri della simulazione
    // ==========================================

    const double interactionRate = 100000.;

    // ==========================================
    // 2. Caricamento della geometria
    // ==========================================

    if (!TGeoManager::Import("../o2sim_geometry.root")) {
        std::cout << "Errore caricamento geometria!"
                  << std::endl;
        return;
    }

    auto* geom = o2::iotof::GeometryTGeo::Instance();

    const int nChipsITOF =
        geom->getITOFNumberOfChips();

    const int nChipsOTOF =
        geom->getOTOFNumberOfChips();

    const int firstChipITOF =
        geom->getIOTOFFirstChipIndex(0);

    const int lastChipITOF =
        firstChipITOF + nChipsITOF - 1;

    std::cout << "\n===== GEOMETRIA =====\n";

    std::cout << "Numero chip ITOF: "
              << nChipsITOF << "\n";

    std::cout << "Numero chip OTOF: "
              << nChipsOTOF << "\n";

    std::cout << "Primo Chip ID ITOF: "
              << firstChipITOF << "\n";

    std::cout << "Ultimo Chip ID ITOF: "
              << lastChipITOF << "\n";

    // ==========================================
    // 3. Determinazione del numero di collisioni
    // ==========================================

    auto* context =
        o2::steer::DigitizationContext::loadFromFile(
            "collisioncontext.root"
        );

    if (!context) {
        std::cout << "Errore caricamento collision context!"
                  << std::endl;
        return;
    }

    const long long nCollisions =
        context->getEventRecords().size();

    if (nCollisions <= 0) {
        std::cout << "Numero di collisioni non valido!"
                  << std::endl;
        return;
    }

    const double normalization =
        interactionRate / nCollisions;

    std::cout << "\n===== COLLISIONI =====\n";

    std::cout << "Numero di collisioni: "
              << nCollisions << "\n";

    std::cout << "Interaction rate: "
              << interactionRate << " Hz\n";

    std::cout << "Fattore di normalizzazione: "
              << normalization << "\n";

    // ==========================================
    // 4. Apertura del file dei digit
    // ==========================================

    TFile* file = TFile::Open("tf3digits.root");

    if (!file || file->IsZombie()) {
        std::cout << "Errore apertura file!"
                  << std::endl;
        return;
    }

    TTree* tree = nullptr;

    file->GetObject("o2sim", tree);

    if (!tree) {
        std::cout << "TTree non trovato!"
                  << std::endl;
        file->Close();
        return;
    }

    // ==========================================
    // 5. Collegamento alla branch dei digit
    // ==========================================

    std::vector<o2::iotof::Digit>* digits = nullptr;

    if (tree->SetBranchAddress("TF3Digit", &digits) < 0) {
        std::cout << "Errore lettura branch!"
                  << std::endl;
        file->Close();
        return;
    }

    // ==========================================
    // 6. Creazione dell'istogramma
    // ==========================================

    TH1D* hDigitsPerChip = new TH1D(
        "hDigitsPerChip",
        "ITOF - Digits per chip;Chip ID;Number of digits",
        nChipsITOF,
        firstChipITOF - 0.5,
        lastChipITOF + 0.5
    );

    hDigitsPerChip->SetDirectory(nullptr);
    hDigitsPerChip->Sumw2();

    // ==========================================
    // 7. Conteggio dei digit
    // ==========================================

    long long totalDigits = 0;
    long long digitsITOF = 0;

    const Long64_t nEntries = tree->GetEntries();

    std::cout << "\nNumero di entries: "
              << nEntries << "\n";

    // Loop sulle entries

    for (Long64_t i = 0; i < nEntries; i++) {

        if (tree->GetEntry(i) <= 0) {
            std::cout << "Errore lettura entry "
                      << i << std::endl;
            file->Close();
            return;
        }

        if (!digits) continue;

        // Loop sui digit

        for (const auto& digit : *digits) {

            totalDigits++;

            int chipID = digit.getChipIndex();

            // Selezione Inner TOF

            if (chipID < firstChipITOF ||
                chipID > lastChipITOF)
                continue;

            hDigitsPerChip->Fill(chipID);

            digitsITOF++;
        }
    }

    // ==========================================
    // 8. Calcolo del rate per chip
    // ==========================================

    TH1D* hRatePerChip =
        (TH1D*) hDigitsPerChip->Clone("hRatePerChip");

    hRatePerChip->SetTitle(
        "ITOF - Digit rate per chip;Chip ID;Digit rate (Hz)"
    );

    hRatePerChip->Scale(normalization);

    // ==========================================
    // 9. Calcolo delle grandezze medie
    // ==========================================

    const double meanDigitsPerChip =
        static_cast<double>(digitsITOF) / nChipsITOF;

    const double meanDigitsPerCollision =
        meanDigitsPerChip / nCollisions;

    const double meanRatePerChip =
        meanDigitsPerChip * normalization;

    const double totalRateITOF =
        digitsITOF * normalization;

    const int maxBin =
        hDigitsPerChip->GetMaximumBin();

    const int maxChipID =
        hDigitsPerChip->GetBinCenter(maxBin);

    // ==========================================
    // 10. Stampa dei risultati
    // ==========================================

    std::cout << "\n===== RISULTATI =====\n";

    std::cout << "Numero totale di digit TF3: "
              << totalDigits << "\n";

    std::cout << "Numero totale di digit ITOF: "
              << digitsITOF << "\n";

    std::cout << "Numero di collisioni: "
              << nCollisions << "\n";

    std::cout << "Numero medio di digit per chip: "
              << meanDigitsPerChip << "\n";

    std::cout << "Digit medi per chip per collisione: "
              << meanDigitsPerCollision << "\n";

    std::cout << "Rate medio per chip: "
              << meanRatePerChip << " Hz\n";

    std::cout << "Rate totale ITOF: "
              << totalRateITOF << " Hz\n";

    std::cout << "Chip con piu' digit: "
              << maxChipID << "\n";

    std::cout << "Numero massimo di digit: "
              << hDigitsPerChip->GetMaximum() << "\n";

    std::cout << "Rate massimo per chip: "
              << hRatePerChip->GetMaximum() << " Hz\n";

    std::cout << "Integrale istogramma digit: "
              << hDigitsPerChip->Integral() << "\n";

    std::cout << "=====================\n";

    // ==========================================
    // 11. Impostazioni grafiche
    // ==========================================

    gStyle->SetOptStat(0);

    // Canvas numero di digit

    TCanvas* c1 = new TCanvas(
        "c1", "Digits per chip", 1200, 600
    );

    c1->SetGrid();

    hDigitsPerChip->SetLineColor(kBlue + 1);
    hDigitsPerChip->SetFillColor(kBlue - 9);
    hDigitsPerChip->SetMinimum(0);

    hDigitsPerChip->Draw("HIST");

    c1->SaveAs("DigitsPerChipITOF.pdf");

    // Canvas rate per chip

    TCanvas* c2 = new TCanvas(
        "c2", "Digit rate per chip", 1200, 600
    );

    c2->SetGrid();

    hRatePerChip->SetLineColor(kRed + 1);
    hRatePerChip->SetFillColor(kRed - 9);
    hRatePerChip->SetMinimum(0);

    hRatePerChip->Draw("HIST");

    c2->SaveAs("DigitRatePerChipITOF.pdf");

    // ==========================================
    // 12. Salvataggio degli istogrammi
    // ==========================================

    TFile output("DigitRatePerChipITOF.root", "RECREATE");

    hDigitsPerChip->Write();
    hRatePerChip->Write();

    output.Close();
    file->Close();
}