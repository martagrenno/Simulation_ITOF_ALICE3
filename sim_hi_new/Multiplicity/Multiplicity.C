#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TStyle.h>

#include "SimulationDataFormat/MCTrack.h"
#include "SimulationDataFormat/O2DatabasePDG.h"

#include <TDatabasePDG.h>
#include <TParticlePDG.h>

#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>

void Multiplicity()
{
    // Apro il file della cinematica
    TFile* file = TFile::Open("../o2sim_Kine.root");

    if (!file || file->IsZombie()) {
        std::cout << "Errore apertura file" << std::endl;
        return;
    }

    TTree* tree = nullptr;
    file->GetObject("o2sim", tree);

    if (!tree) return;

    // Leggo le tracce MC
    std::vector<o2::MCTrack>* tracks = nullptr;

    if (tree->SetBranchAddress("MCTrack", &tracks) < 0)
        return;

    int nEvents = tree->GetEntries();

    // Database delle particelle
    auto* pdgDB = o2::O2DatabasePDG::Instance();

    std::vector<int> multiplicity;

    int eventID = 0;
    int nCharged = 0;
    int nChargedPrimary = 0;
    int nChargedPt50 = 0;
    int 

    long long totalCharged = 0;
    long long unknownPDG = 0;

    // File in cui salvo la molteplicità delle collisioni
    TFile output("Multiplicity.root", "RECREATE");

    TTree* tMultiplicity = new TTree(
        "Multiplicity", "Charged multiplicity per event"
    );

    tMultiplicity->Branch("eventID", &eventID, "eventID/I");
    tMultiplicity->Branch("nCharged", &nCharged, "nCharged/I");
    tMultiplicity->Branch("nChargedPrimary", &nChargedPrimary,
                          "nChargedPrimary/I");
    tMultiplicity->Branch("nChargedPt50", &nChargedPt50, "nChargedPt50/I");

    // Ciclo sulle collisioni
    for (eventID = 0; eventID < nEvents; eventID++)
    {
        if (tree->GetEntry(eventID) <= 0 || !tracks)
            return;

        nCharged = 0;
        nChargedPrimary = 0;
        nChargedPt50 = 0;

        // Ciclo sulle particelle
        for (const auto& track : *tracks)
        {
            if (track.GetPt() <= 0.) continue;

            double eta = track.GetEta();

            // Selezione in eta
            if (!std::isfinite(eta) || std::abs(eta) >= 0.5)
                continue;

            // Verifico la carica della particella
            auto* particle = pdgDB->GetParticle(
                track.GetPdgCode()
            );

            if (!particle) {
                unknownPDG++;
                continue;
            }

            // Escludo le particelle neutre
            if (particle->Charge() == 0.)
                continue;

            nCharged++;

            // Conto le particelle cariche con pt > 50 MeV/c
            if (track.GetPt() > 0.05)
            nChargedPt50++;

            // Conto separatamente i primari MC
            if (track.isPrimary())
                nChargedPrimary++;
            
        }

        multiplicity.push_back(nCharged);
        totalCharged += nCharged;

        tMultiplicity->Fill();

        std::cout << "Event: " << eventID
                  << " N charged: " << nCharged
                  << " N charged primary: " << nChargedPrimary
                  << std::endl;
    }

    if (multiplicity.empty()) return;

    // Determino la molteplicità massima
    int maxMultiplicity = *std::max_element(
        multiplicity.begin(), multiplicity.end()
    );

    // Istogramma della molteplicità
    TH1D* hMultiplicity = new TH1D(
        "hMultiplicity",
        ";N_{ch} (|#eta| < 0.5);Number of events",
        100, 0, maxMultiplicity + 1
    );

    for (int n : multiplicity)
        hMultiplicity->Fill(n);

    // Risultati
    std::cout << "\nNumero eventi: " << nEvents << std::endl;

    std::cout << "Molteplicità media: "
              << double(totalCharged) / nEvents << std::endl;

    std::cout << "Molteplicità massima: "
              << maxMultiplicity << std::endl;

    std::cout << "Tracce nel range con PDG non riconosciuto: "
              << unknownPDG << std::endl;

    // Disegno la distribuzione
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    TCanvas* c1 = new TCanvas(
        "cMultiplicity", "Multiplicity", 1000, 700
    );

    hMultiplicity->SetLineColor(kBlue + 1);
    hMultiplicity->SetLineWidth(2);

    hMultiplicity->Draw("HIST");

    c1->SaveAs("Multiplicity.pdf");

    output.cd();

    hMultiplicity->Write();
    tMultiplicity->Write();

    output.Close();
    file->Close();
}