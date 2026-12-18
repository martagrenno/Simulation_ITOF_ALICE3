#include <TFile.h>
#include <TTree.h>

#include "ITSMFTSimulation/Hit.h"
#include "SimulationDataFormat/MCTrack.h"

#include <iostream>
#include <vector>

void CheckHitPrimarySecondary()
{
    // Apro i file delle hit e della cinematica
    TFile* hitFile = TFile::Open("o2sim_HitsTF3.root");
    TFile* kineFile = TFile::Open("o2sim_Kine.root");

    if (!hitFile || hitFile->IsZombie() ||
        !kineFile || kineFile->IsZombie()) {
        std::cout << "Errore apertura file" << std::endl;
        return;
    }

    TTree* hitTree = nullptr;
    TTree* kineTree = nullptr;

    hitFile->GetObject("o2sim", hitTree);
    kineFile->GetObject("o2sim", kineTree);

    if (!hitTree || !kineTree) {
        std::cout << "Tree non trovato" << std::endl;
        return;
    }

    // Leggo le branch
    std::vector<o2::itsmft::Hit>* hits = nullptr;
    std::vector<o2::MCTrack>* tracks = nullptr;

    if (hitTree->SetBranchAddress("TF3Hit", &hits) < 0 ||
        kineTree->SetBranchAddress("MCTrack", &tracks) < 0) {
        std::cout << "Errore lettura branch" << std::endl;
        return;
    }

    int nEvents = hitTree->GetEntries();

    // Controllo il numero di eventi
    if (nEvents != kineTree->GetEntries()) {
        std::cout << "Numero di eventi differente" << std::endl;
        return;
    }

    // Chip ID dell'ITOF
    const int firstChip = 0;
    const int lastChip = 2351;

    // Contatori
    long long nHitsTotal = 0;
    long long nHitsPrimary = 0;
    long long nHitsSecondary = 0;
    long long nInvalid = 0;

    int nPrinted = 0;

    // Ciclo sugli eventi
    for (int iEvent = 0; iEvent < nEvents; iEvent++)
    {
        if (hitTree->GetEntry(iEvent) <= 0 ||
            kineTree->GetEntry(iEvent) <= 0 ||
            !hits || !tracks) {
            std::cout << "Errore lettura evento" << std::endl;
            return;
        }

        // Ciclo sulle hit
        for (const auto& hit : *hits)
        {
            int chipID = hit.GetDetectorID();

            // Seleziono solo l'ITOF
            if (chipID < firstChip || chipID > lastChip)
                continue;

            nHitsTotal++;

            int trackID = hit.GetTrackID();

            // Controllo il Track ID
            if (trackID < 0 ||
                static_cast<std::size_t>(trackID) >= tracks->size())
            {
                nInvalid++;
                continue;
            }

            // Recupero la traccia associata alla hit
            const auto& track = (*tracks)[trackID];

            // Distinguo primari e secondari
            if (track.isPrimary())
            {
                nHitsPrimary++;
            }
            else
            {
                nHitsSecondary++;
            }

            // Stampo le prime 20 hit valide
            if (nPrinted < 20)
            {
                std::cout << "Event: " << iEvent
                          << " Chip: " << chipID
                          << " Track: " << trackID
                          << " PDG: " << track.GetPdgCode()
                          << " Mother: " << track.getMotherTrackId()
                          << " Process: " << track.getProcess()
                          << " Primary: " << track.isPrimary()
                          << std::endl;

                nPrinted++;
            }
        }
    }

    // Risultati
    std::cout << "\nNumero eventi: " << nEvents << std::endl;
    std::cout << "Hit ITOF totali: " << nHitsTotal << std::endl;
    std::cout << "Hit primarie: " << nHitsPrimary << std::endl;
    std::cout << "Hit secondarie: " << nHitsSecondary << std::endl;
    std::cout << "Hit non classificate: " << nInvalid << std::endl;

    if (nHitsTotal > 0)
    {
        std::cout << "Percentuale primarie: "
                  << 100. * nHitsPrimary / nHitsTotal
                  << "%" << std::endl;

        std::cout << "Percentuale secondarie: "
                  << 100. * nHitsSecondary / nHitsTotal
                  << "%" << std::endl;

        std::cout << "Percentuale non classificate: "
                  << 100. * nInvalid / nHitsTotal
                  << "%" << std::endl;
    }

    // Controllo finale
    if (nHitsTotal == nHitsPrimary + nHitsSecondary + nInvalid)
    {
        std::cout << "Controllo conteggi OK" << std::endl;
    }

    hitFile->Close();
    kineFile->Close();
}