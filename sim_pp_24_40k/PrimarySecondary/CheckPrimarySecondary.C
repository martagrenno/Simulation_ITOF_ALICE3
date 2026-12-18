#include <TFile.h>
#include <TTree.h>

#include "SimulationDataFormat/MCTrack.h"

#include <iostream>
#include <vector>

void CheckPrimarySecondary()
{
    // Apro il file della cinematica
    TFile* file = TFile::Open("o2sim_Kine.root");

    if (!file || file->IsZombie()) {
        std::cout << "Errore apertura file" << std::endl;
        return;
    }

    TTree* tree = nullptr;
    file->GetObject("o2sim", tree);

    if (!tree) {
        std::cout << "Tree non trovato" << std::endl;
        file->Close();
        return;
    }

    // Leggo le tracce MC
    std::vector<o2::MCTrack>* tracks = nullptr;

    if (tree->SetBranchAddress("MCTrack", &tracks) < 0) {
        std::cout << "Branch MCTrack non trovata" << std::endl;
        file->Close();
        return;
    }

    int nEvents = tree->GetEntries();

    long long nPrimary = 0;
    long long nSecondary = 0;
    long long nTotal = 0;

    // Ciclo sugli eventi
    for (int iEvent = 0; iEvent < nEvents; iEvent++)
    {
        if (tree->GetEntry(iEvent) <= 0 || !tracks) {
            std::cout << "Errore lettura evento" << std::endl;
            file->Close();
            return;
        }

        // Ciclo sulle tracce
        for (int iTrack = 0; iTrack < tracks->size(); iTrack++)
        {
            const auto& track = (*tracks)[iTrack];

            nTotal++;

            if (track.isPrimary())
            {
                nPrimary++;
            }
            else
            {
                nSecondary++;
            }

            // Stampo le prime 20 tracce del primo evento
            if (iEvent == 0 && iTrack < 20)
            {
                std::cout << "Track ID: " << iTrack
                          << " PDG: " << track.GetPdgCode()
                          << " Mother: " << track.getMotherTrackId()
                          << " Process: " << track.getProcess()
                          << " Primary: " << track.isPrimary()
                          << std::endl;
            }
        }
    }

    // Risultati
    std::cout << "\nNumero eventi: " << nEvents << std::endl;
    std::cout << "Tracce totali: " << nTotal << std::endl;
    std::cout << "Primari: " << nPrimary << std::endl;
    std::cout << "Secondari: " << nSecondary << std::endl;

    if (nTotal > 0)
    {
        double fPrimary = double(nPrimary) / nTotal;
        double fSecondary = double(nSecondary) / nTotal;

        std::cout << "Percentuale primari: "
                  << fPrimary * 100 << "%" << std::endl;

        std::cout << "Percentuale secondari: "
                  << fSecondary * 100 << "%" << std::endl;
    }

    file->Close();
}







