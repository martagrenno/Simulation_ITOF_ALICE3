#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TGeoManager.h>

#include "ITSMFTSimulation/Hit.h"
#include "IOTOFBase/GeometryTGeo.h"

#include <iostream>
#include <vector>

void HitRatePerChipITOF()
{
    // Interaction rate PbPb
    const double interactionRate = 24000000.;

    // Carico la geometria
    if (!TGeoManager::Import("../o2sim_geometry.root")) {
        std::cerr << "Errore geometria" << std::endl;
        return;
    }

    auto* geom = o2::iotof::GeometryTGeo::Instance();

    if (!geom) return;

    const int nChipsITOF =
        geom->getITOFNumberOfChips();

    const int nChipsOTOF =
        geom->getOTOFNumberOfChips();

    const int firstChip =
        geom->getIOTOFFirstChipIndex(0);

    const int lastChip =
        firstChip + nChipsITOF - 1;

    const int firstChipOTOF =
        geom->getIOTOFFirstChipIndex(1);

    const int lastChipOTOF =
        firstChipOTOF + nChipsOTOF - 1;

    // Apro il file delle hit
    TFile* file = TFile::Open("../o2sim_HitsTF3.root");

    if (!file || file->IsZombie()) return;

    TTree* tree = nullptr;
    file->GetObject("o2sim", tree);

    if (!tree) {
        file->Close();
        return;
    }

    // Leggo il branch delle hit
    std::vector<o2::itsmft::Hit>* hits = nullptr;

    if (tree->SetBranchAddress("TF3Hit", &hits) < 0) {
        file->Close();
        return;
    }

    const Long64_t nEvents = tree->GetEntries();

    if (nEvents <= 0) {
        file->Close();
        return;
    }

    const double normalization =
        interactionRate / nEvents;

    // Creo l'istogramma delle hit per chip
    TH1D* hHitsPerChip = new TH1D(
        "hHitsPerChip",
        "Hits per chip;Chip ID;Number of hits",
        nChipsITOF,
        firstChip - 0.5,
        lastChip + 0.5
    );

    hHitsPerChip->SetDirectory(nullptr);
    hHitsPerChip->Sumw2();

    long long totalHits = 0;
    long long hitsITOF = 0;
    long long hitsOTOF = 0;
    long long invalidHits = 0;

    // Loop sugli eventi
    for (Long64_t i = 0; i < nEvents; i++) {

        if (tree->GetEntry(i) <= 0 || !hits) {
            std::cerr << "Errore lettura evento "
                      << i << std::endl;
            file->Close();
            return;
        }

        // Loop sulle hit
        for (const auto& hit : *hits) {

            totalHits++;

            int chipID = hit.GetDetectorID();

            // Tengo solo le hit dell'ITOF
            if (chipID >= firstChip &&
                chipID <= lastChip) {

                hHitsPerChip->Fill(chipID);
                hitsITOF++;
            }
            else if (chipID >= firstChipOTOF &&
                     chipID <= lastChipOTOF) {

                hitsOTOF++;
            }
            else {

                invalidHits++;
            }
        }
    }

    // Calcolo l'hit rate per chip
    TH1D* hHitRatePerChip =
        (TH1D*) hHitsPerChip->Clone("hHitRatePerChip");

    hHitRatePerChip->SetDirectory(nullptr);

    hHitRatePerChip->SetTitle(
        "Hit rate per chip;Chip ID;Hit rate (Hz)"
    );

    hHitRatePerChip->Scale(normalization);

    // Calcolo i valori medi
    const double meanHitsPerChip =
        double(hitsITOF) / nChipsITOF;

    const double meanHitsPerEventPerChip =
        meanHitsPerChip / nEvents;

    const double meanHitRate =
        hHitRatePerChip->Integral() / nChipsITOF;

    // Stampo i risultati
    std::cout << "\n===== RISULTATI =====\n";

    std::cout << "Numero eventi: "
              << nEvents << "\n";

    std::cout << "Interaction rate: "
              << interactionRate << " Hz\n";

    std::cout << "Fattore di normalizzazione: "
              << normalization << "\n";

    std::cout << "Numero chip ITOF: "
              << nChipsITOF << "\n";

    std::cout << "Hit totali TF3: "
              << totalHits << "\n";

    std::cout << "Hit ITOF: "
              << hitsITOF << "\n";

    std::cout << "Hit OTOF: "
              << hitsOTOF << "\n";

    std::cout << "Hit con ID non valido: "
              << invalidHits << "\n";

    std::cout << "Hit medie per chip: "
              << meanHitsPerChip << "\n";

    std::cout << "Hit medie per chip per evento: "
              << meanHitsPerEventPerChip << "\n";

    std::cout << "Hit rate medio per chip: "
              << meanHitRate << " Hz\n";

    std::cout << "Hit rate totale ITOF: "
              << hHitRatePerChip->Integral()
              << " Hz\n";

    std::cout << "Hit rate massimo per chip: "
              << hHitRatePerChip->GetMaximum()
              << " Hz\n";

    std::cout << "=====================\n";

    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Grafico delle hit per chip
    TCanvas* c1 = new TCanvas(
        "cHits", "Hits per chip", 1200, 600
    );

    c1->SetGrid();

    hHitsPerChip->SetLineColor(kBlue + 1);
    hHitsPerChip->SetMinimum(0);

    hHitsPerChip->Draw("HIST");

    c1->SaveAs("HitsPerChipITOF.pdf");

    // Grafico dell'hit rate
    TCanvas* c2 = new TCanvas(
        "cHitRate", "Hit rate per chip", 1200, 600
    );

    c2->SetGrid();

    hHitRatePerChip->SetLineColor(kRed + 1);
    hHitRatePerChip->SetMinimum(0);

    hHitRatePerChip->Draw("HIST");

    c2->SaveAs("HitRatePerChipITOF.pdf");

    // Salvo gli istogrammi
    TFile output("HitRatePerChipITOF.root", "RECREATE");

    hHitsPerChip->Write();
    hHitRatePerChip->Write();

    output.Close();
    file->Close();
}