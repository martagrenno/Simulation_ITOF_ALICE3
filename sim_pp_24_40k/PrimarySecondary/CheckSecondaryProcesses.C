
#include <TFile.h>
#include <TTree.h>

#include "ITSMFTSimulation/Hit.h"
#include "SimulationDataFormat/MCTrack.h"
#include "TMCProcess.h"

#include <iostream>
#include <vector>
#include <map>
#include <iomanip>

void CheckSecondaryProcesses()
{
    // Apro i file delle hit e della cinematica
    TFile* hitFile = TFile::Open("o2sim_HitsTF3.root");
    TFile* kineFile = TFile::Open("o2sim_Kine.root");

    if (!hitFile || hitFile->IsZombie() ||
        !kineFile || kineFile->IsZombie()) {
        std::cout << "Errore apertura file" << std::endl;
        return;
    }

    // Recupero i tree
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

    const int nEvents = hitTree->GetEntries();

    if (nEvents <= 0 || nEvents != kineTree->GetEntries()) {
        std::cout << "Numero eventi non valido" << std::endl;
        return;
    }

    // Chip dell'ITOF
    const int firstChip = 0;
    const int lastChip = 2351;

    // Contatori
    long long nHitsTotal = 0;
    long long nHitsPrimary = 0;
    long long nHitsSecondary = 0;
    long long nInvalid = 0;

    long long nDecay = 0;
    long long nNonDecay = 0;

    // Contatori per processo e specie
    std::map<int, long long> processCounts;
    std::map<int, long long> pdgCounts;

    // Contatori dei PDG per ogni processo
    std::map<int, std::map<int, long long>> processPdgCounts;

    // Ciclo sugli eventi
    for (int iEvent = 0; iEvent < nEvents; iEvent++)
    {
        if (hitTree->GetEntry(iEvent) <= 0 ||
            kineTree->GetEntry(iEvent) <= 0 ||
            !hits || !tracks) {
            std::cout << "Errore lettura evento" << std::endl;
            return;
        }

        // Ciclo su tutte le hit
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

            // Recupero la traccia MC
            const auto& track = (*tracks)[trackID];

            // Distinguo primari e secondari
            if (track.isPrimary())
            {
                nHitsPrimary++;
                continue;
            }

            nHitsSecondary++;

            // Processo di produzione e PDG
            int process = track.getProcess();
            int pdg = track.GetPdgCode();

            processCounts[process]++;
            pdgCounts[pdg]++;
            processPdgCounts[process][pdg]++;

            // Distinguo decadimenti e altri processi
            if (process == TMCProcess::kPDecay)
            {
                nDecay++;
            }
            else
            {
                nNonDecay++;
            }
        }
    }

    std::cout << std::fixed << std::setprecision(4);

    // Risultati generali
    std::cout << "\n===== RISULTATI GENERALI =====\n";

    std::cout << "Numero eventi: " << nEvents << std::endl;
    std::cout << "Hit totali: " << nHitsTotal << std::endl;
    std::cout << "Hit primarie: " << nHitsPrimary << std::endl;
    std::cout << "Hit secondarie: " << nHitsSecondary << std::endl;
    std::cout << "Hit non classificate: " << nInvalid << std::endl;

    if (nHitsSecondary == 0) {
        std::cout << "Nessuna hit secondaria" << std::endl;
        return;
    }

    // Distribuzione dei processi
    std::cout << "\n===== PROCESSI SECONDARI =====\n";

    long long sumProcesses = 0;

    for (const auto& entry : processCounts)
    {
        int process = entry.first;
        long long count = entry.second;

        double fraction = 100. * count / nHitsSecondary;

        std::cout << "Process ID: " << process
                  << "   Hit: " << count
                  << "   Percentuale: " << fraction
                  << "%" << std::endl;

        sumProcesses += count;
    }

    // Distribuzione delle specie
    std::cout << "\n===== PDG SECONDARI =====\n";

    long long sumPdg = 0;

    for (const auto& entry : pdgCounts)
    {
        int pdg = entry.first;
        long long count = entry.second;

        double fraction = 100. * count / nHitsSecondary;

        std::cout << "PDG: " << pdg
                  << "   Hit: " << count
                  << "   Percentuale: " << fraction
                  << "%" << std::endl;

        sumPdg += count;
    }

    // Distribuzione delle specie per processo
    std::cout << "\n===== PDG PER PROCESSO =====\n";

    long long sumProcessPdg = 0;

    for (const auto& processEntry : processPdgCounts)
    {
        int process = processEntry.first;

        std::cout << "\nProcess ID: " << process << std::endl;

        for (const auto& pdgEntry : processEntry.second)
        {
            int pdg = pdgEntry.first;
            long long count = pdgEntry.second;

            double fraction =
                100. * count / processCounts.at(process);

            std::cout << "   PDG: " << pdg
                      << "   Hit: " << count
                      << "   Percentuale nel processo: "
                      << fraction << "%" << std::endl;

            sumProcessPdg += count;
        }
    }

    // Separazione dei decadimenti
    std::cout << "\n===== DECADIMENTI E ALTRI PROCESSI =====\n";

    std::cout << "Process ID del decadimento: "
              << static_cast<int>(TMCProcess::kPDecay)
              << std::endl;

    std::cout << "Secondarie da decadimento: "
              << nDecay << std::endl;

    std::cout << "Secondarie da altri processi: "
              << nNonDecay << std::endl;

    std::cout << "Percentuale decadimento: "
              << 100. * nDecay / nHitsSecondary
              << "%" << std::endl;

    std::cout << "Percentuale altri processi: "
              << 100. * nNonDecay / nHitsSecondary
              << "%" << std::endl;

    std::cout << "\nHit da decadimento per collisione: "
              << double(nDecay) / nEvents << std::endl;

    std::cout << "Hit da altri processi per collisione: "
              << double(nNonDecay) / nEvents << std::endl;

    // Controllo finale
    std::cout << "\n===== CONTROLLI =====\n";

    if (nHitsTotal == nHitsPrimary + nHitsSecondary + nInvalid &&
        nHitsSecondary == sumProcesses &&
        nHitsSecondary == sumPdg &&
        nHitsSecondary == sumProcessPdg &&
        nHitsSecondary == nDecay + nNonDecay)
    {
        std::cout << "Controllo conteggi OK" << std::endl;
    }
    else
    {
        std::cout << "Errore nei conteggi" << std::endl;
    }

    hitFile->Close();
    kineFile->Close();
}
