
#include <TFile.h>
#include <TTree.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>

#include "ITSMFTSimulation/Hit.h"
#include "SimulationDataFormat/MCTrack.h"
#include "TMCProcess.h"

#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <cmath>
#include <iomanip>
#include <string>

void CheckSecondaryProductionVertices()
{
    gStyle->SetOptStat(0);
    gStyle->SetPalette(55);

    // Apro i file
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

    // Chip ITOF
    const int firstChip = 0;
    const int lastChip = 2351;

    // Categorie delle particelle
    const int nCategories = 5;

    const char* names[nCategories] = {
        "Primary",
        "Decay",
        "PairProduction",
        "Hadronic",
        "OtherSecondary"
    };

    const char* titles[nCategories] = {
        "Primary particles",
        "Decay secondaries",
        "Pair production secondaries",
        "Hadronic secondaries",
        "Other secondaries"
    };

    // Istogrammi pesati per hit
    TH2D* hVerticesHits[nCategories];

    // Istogrammi delle tracce distinte
    TH2D* hVerticesTracks[nCategories];

    for (int i = 0; i < nCategories; i++)
    {
        hVerticesHits[i] = new TH2D(
            Form("hVerticesHits_%s", names[i]),
            Form("%s;z_{prod} (cm);r_{prod} (cm);Hits", titles[i]),
            600, -300., 300.,
            300, 0., 150.
        );

        hVerticesTracks[i] = new TH2D(
            Form("hVerticesTracks_%s", names[i]),
            Form("%s;z_{prod} (cm);r_{prod} (cm);Tracks", titles[i]),
            600, -300., 300.,
            300, 0., 150.
        );

        hVerticesHits[i]->SetDirectory(nullptr);
        hVerticesTracks[i]->SetDirectory(nullptr);
    }

    // Contatori
    long long nHitsTotal = 0;
    long long nInvalid = 0;

    long long nHits[nCategories] = {};
    long long nTracks[nCategories] = {};

    long long nInvalidVertexHits[nCategories] = {};
    long long nInvalidVertexTracks[nCategories] = {};

    long long nOutsideHits[nCategories] = {};
    long long nOutsideTracks[nCategories] = {};

    long long nMissingMotherHits[nCategories] = {};
    long long nMissingMotherTracks[nCategories] = {};

    // PDG delle madri per processo
    std::map<int, std::map<int, long long>> motherPdgHits;
    std::map<int, std::map<int, long long>> motherPdgTracks;

    // Numero di hit per PDG e processo
    std::map<int, std::map<int, long long>> processPdgHits;
    std::map<int, std::map<int, long long>> processPdgTracks;

    // Ciclo sugli eventi
    for (int iEvent = 0; iEvent < nEvents; iEvent++)
    {
        if (hitTree->GetEntry(iEvent) <= 0 ||
            kineTree->GetEntry(iEvent) <= 0 ||
            !hits || !tracks) {
            std::cout << "Errore lettura evento" << std::endl;
            return;
        }

        // Track ID gia incontrati in questo evento
        std::set<int> seenTracks;

        // Ciclo su tutte le hit
        for (const auto& hit : *hits)
        {
            int chipID = hit.GetDetectorID();

            if (chipID < firstChip || chipID > lastChip)
                continue;

            nHitsTotal++;

            int trackID = hit.GetTrackID();

            if (trackID < 0 ||
                static_cast<std::size_t>(trackID) >= tracks->size())
            {
                nInvalid++;
                continue;
            }

            // Recupero la traccia MC
            const auto& track = (*tracks)[trackID];

            int process = track.getProcess();
            int pdg = track.GetPdgCode();

            // Classifico la particella
            int category = -1;

            if (track.isPrimary())
            {
                category = 0;
            }
            else if (process == TMCProcess::kPDecay)
            {
                category = 1;
            }
            else if (process == TMCProcess::kPPair)
            {
                category = 2;
            }
            else if (process == 13 ||
                     process == 20 ||
                     process == 23)
            {
                category = 3;
            }
            else
            {
                category = 4;
            }

            // Conto tutte le hit
            nHits[category]++;

            // Controllo se ho gia incontrato questa traccia
            bool newTrack = seenTracks.insert(trackID).second;

            if (newTrack)
                nTracks[category]++;

            // Coordinate del vertice di produzione
            double xProd = track.GetStartVertexCoordinatesX();
            double yProd = track.GetStartVertexCoordinatesY();
            double zProd = track.GetStartVertexCoordinatesZ();

            double rProd = std::hypot(xProd, yProd);

            // Controllo le coordinate
            if (std::isfinite(rProd) && std::isfinite(zProd))
            {
                // Riempio una volta per ogni hit
                hVerticesHits[category]->Fill(zProd, rProd);

                // Riempio una volta per ogni traccia
                if (newTrack)
                    hVerticesTracks[category]->Fill(zProd, rProd);

                // Controllo i vertici fuori dal grafico
                if (zProd < -300. || zProd >= 300. ||
                    rProd >= 150.)
                {
                    nOutsideHits[category]++;

                    if (newTrack)
                        nOutsideTracks[category]++;
                }
            }
            else
            {
                nInvalidVertexHits[category]++;

                if (newTrack)
                    nInvalidVertexTracks[category]++;
            }

            // Studio le specie delle particelle secondarie
            if (category != 0)
            {
                processPdgHits[process][pdg]++;

                if (newTrack)
                    processPdgTracks[process][pdg]++;

                // Recupero la particella madre
                int motherID = track.getMotherTrackId();

                if (motherID >= 0 &&
                    static_cast<std::size_t>(motherID) < tracks->size())
                {
                    const auto& mother = (*tracks)[motherID];

                    int motherPdg = mother.GetPdgCode();

                    motherPdgHits[process][motherPdg]++;

                    if (newTrack)
                        motherPdgTracks[process][motherPdg]++;
                }
                else
                {
                    nMissingMotherHits[category]++;

                    if (newTrack)
                        nMissingMotherTracks[category]++;
                }
            }
        }
    }

    std::cout << std::fixed << std::setprecision(4);

    // Risultati generali
    std::cout << "\n===== RISULTATI GENERALI =====\n";

    std::cout << "Numero eventi: " << nEvents << std::endl;
    std::cout << "Hit totali: " << nHitsTotal << std::endl;
    std::cout << "Hit non classificate: " << nInvalid << std::endl;

    long long sumHits = 0;
    long long sumTracks = 0;

    // Risultati per categoria
    for (int i = 0; i < nCategories; i++)
    {
        std::cout << "\n===== " << titles[i] << " =====\n";

        std::cout << "Hit: " << nHits[i] << std::endl;

        std::cout << "Tracce distinte: "
                  << nTracks[i] << std::endl;

        if (nTracks[i] > 0)
        {
            std::cout << "Hit medie per traccia: "
                      << double(nHits[i]) / nTracks[i]
                      << std::endl;
        }

        std::cout << "Hit per collisione: "
                  << double(nHits[i]) / nEvents
                  << std::endl;

        std::cout << "Hit con vertice non valido: "
                  << nInvalidVertexHits[i] << std::endl;

        std::cout << "Tracce con vertice non valido: "
                  << nInvalidVertexTracks[i] << std::endl;

        std::cout << "Hit con vertice fuori dal grafico: "
                  << nOutsideHits[i] << std::endl;

        std::cout << "Tracce con vertice fuori dal grafico: "
                  << nOutsideTracks[i] << std::endl;

        std::cout << "Hit senza madre valida: "
                  << nMissingMotherHits[i] << std::endl;

        std::cout << "Tracce senza madre valida: "
                  << nMissingMotherTracks[i] << std::endl;

        sumHits += nHits[i];
        sumTracks += nTracks[i];
    }

    // Controlli
    std::cout << "\n===== CONTROLLI =====\n";

    std::cout << "Somma hit classificate: "
              << sumHits << std::endl;

    std::cout << "Tracce distinte totali: "
              << sumTracks << std::endl;

    std::cout << "Hit secondarie: "
              << sumHits - nHits[0] << std::endl;

    bool countsOK = (sumHits + nInvalid == nHitsTotal);

    // Controllo anche gli istogrammi
    for (int i = 0; i < nCategories; i++)
    {
        if (hVerticesHits[i]->GetEntries() !=
            nHits[i] - nInvalidVertexHits[i])
            countsOK = false;

        if (hVerticesTracks[i]->GetEntries() !=
            nTracks[i] - nInvalidVertexTracks[i])
            countsOK = false;
    }

    if (countsOK)
        std::cout << "Controllo conteggi OK" << std::endl;
    else
        std::cout << "Errore nei conteggi" << std::endl;

    // PDG delle particelle per processo
    std::cout << "\n===== PDG DELLE SECONDARIE =====\n";

    for (const auto& processEntry : processPdgHits)
    {
        int process = processEntry.first;

        std::cout << "\nProcess ID: " << process << std::endl;

        for (const auto& pdgEntry : processEntry.second)
        {
            int pdg = pdgEntry.first;
            long long count = pdgEntry.second;

            long long countTracks =
                processPdgTracks[process][pdg];

            std::cout << "PDG: " << pdg
                      << "  Hit: " << count
                      << "  Tracce: " << countTracks
                      << "  Hit/traccia: "
                      << double(count) / countTracks
                      << std::endl;
        }
    }

    // PDG delle particelle madri
    std::cout << "\n===== PDG DELLE MADRI =====\n";

    for (const auto& processEntry : motherPdgHits)
    {
        int process = processEntry.first;

        std::cout << "\nProcess ID: " << process << std::endl;

        for (const auto& motherEntry : processEntry.second)
        {
            int motherPdg = motherEntry.first;
            long long count = motherEntry.second;

            long long countTracks =
                motherPdgTracks[process][motherPdg];

            std::cout << "Mother PDG: " << motherPdg
                      << "  Hit delle figlie: " << count
                      << "  Tracce figlie: " << countTracks
                      << std::endl;
        }
    }

    // Apro il file di output
    TFile* outFile = TFile::Open(
        "CheckSecondaryProductionVertices.root",
        "RECREATE"
    );

    if (!outFile || outFile->IsZombie()) {
        std::cout << "Errore apertura file output" << std::endl;
        return;
    }

    // Grafici pesati per hit
    TCanvas* c1 = new TCanvas(
        "cVerticesHits", "Production vertices - Hits",
        1500, 1000
    );

    c1->Divide(3, 2);

    for (int i = 0; i < nCategories; i++)
    {
        c1->cd(i + 1);

        gPad->SetTicks(1, 1);
        gPad->SetRightMargin(0.17);
        gPad->SetLogz();

        hVerticesHits[i]->Draw("COLZ");
    }

    c1->SaveAs("ProductionVerticesHits.pdf");

    // Grafici delle tracce distinte
    TCanvas* c2 = new TCanvas(
        "cVerticesTracks", "Production vertices - Tracks",
        1500, 1000
    );

    c2->Divide(3, 2);

    for (int i = 0; i < nCategories; i++)
    {
        c2->cd(i + 1);

        gPad->SetTicks(1, 1);
        gPad->SetRightMargin(0.17);
        gPad->SetLogz();

        hVerticesTracks[i]->Draw("COLZ");
    }

    c2->SaveAs("ProductionVerticesTracks.pdf");

    // Zoom nella regione interna del detector
    TCanvas* c3 = new TCanvas(
        "cVerticesZoom", "Production vertices - Zoom",
        1500, 1000
    );

    c3->Divide(3, 2);

    for (int i = 0; i < nCategories; i++)
    {
        c3->cd(i + 1);

        gPad->SetTicks(1, 1);
        gPad->SetRightMargin(0.17);
        gPad->SetLogz();

        TH2D* hZoom = (TH2D*)hVerticesHits[i]->Clone(
            Form("hVerticesZoom_%s", names[i])
        );

        hZoom->SetDirectory(nullptr);

        hZoom->GetXaxis()->SetRangeUser(-80., 80.);
        hZoom->GetYaxis()->SetRangeUser(0., 30.);

        hZoom->Draw("COLZ");

        outFile->cd();
        hZoom->Write();
    }

    c3->SaveAs("ProductionVerticesHitsZoom.pdf");

    // Salvo tutti gli istogrammi
    outFile->cd();

    for (int i = 0; i < nCategories; i++)
    {
        hVerticesHits[i]->Write();
        hVerticesTracks[i]->Write();
    }

    c1->Write();
    c2->Write();
    c3->Write();

    outFile->Close();
    hitFile->Close();
    kineFile->Close();

    std::cout << "\nAnalisi terminata" << std::endl;
}
 