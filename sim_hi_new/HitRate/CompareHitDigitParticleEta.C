#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TGeoManager.h>

#include "ITSMFTSimulation/Hit.h"
#include "SimulationDataFormat/MCTrack.h"
#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "DataFormatsIOTOF/Digit.h"
#include "SimulationDataFormat/MCCompLabel.h"
#include "SimulationDataFormat/ConstMCTruthContainer.h"
#include "SimulationDataFormat/IOMCTruthContainerView.h"
#include "SimulationDataFormat/DigitizationContext.h"

#include <iostream>
#include <vector>
#include <cmath>
#include <map>
#include <set>
#include <algorithm>
#include <utility>

void CompareHitDigitParticleEta(
    double interactionRate = 100000.)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // =============================================
    // 1. CARICAMENTO DELLA GEOMETRIA
    // =============================================

    if (!TGeoManager::Import("../o2sim_geometry.root") ||
        !gGeoManager)
    {
        std::cout << "Errore caricamento geometria"
                  << std::endl;
        return;
    }

    auto* geom = o2::iotof::GeometryTGeo::Instance();

    // Recupero il numero e gli indici dei chip ITOF
    const int nChips = geom->getITOFNumberOfChips();
    const int firstChip = geom->getIOTOFFirstChipIndex(0);
    const int lastChip = firstChip + nChips - 1;

    // Calcolo l'area attiva di un singolo chip
    const auto& specs =
        o2::iotof::ChipSpecificsParam::Instance();

    const double chipArea =
        specs.ActiveMatrixSizeRows() *
        specs.ActiveMatrixSizeCols();

    // Calcolo l'area attiva totale dell'ITOF
    const double totalArea = nChips * chipArea;

    if (totalArea <= 0. || interactionRate <= 0.)
    {
        std::cout << "Area o interaction rate non validi"
                  << std::endl;
        return;
    }

    std::cout << "\n===== GEOMETRIA =====\n";

    std::cout << "Numero chip ITOF: "
              << nChips << std::endl;

    std::cout << "Primo chip: "
              << firstChip << std::endl;

    std::cout << "Ultimo chip: "
              << lastChip << std::endl;

    std::cout << "Area chip: "
              << chipArea << " cm2" << std::endl;

    std::cout << "Area totale: "
              << totalArea << " cm2" << std::endl;


    // =============================================
    // 2. APERTURA DEI FILE ROOT
    // =============================================

    TFile* hitFile = TFile::Open(
        "../o2sim_HitsTF3.root"
    );

    TFile* kineFile = TFile::Open(
        "../o2sim_Kine.root"
    );

    TFile* digitMask0File = TFile::Open(
        "../Results_mask_0/tf3digits.root"
    );

    TFile* digitStandardFile = TFile::Open(
        "../Results_mask_standard/tf3digits.root"
    );

    if (!hitFile || hitFile->IsZombie() ||
        !kineFile || kineFile->IsZombie() ||
        !digitMask0File || digitMask0File->IsZombie() ||
        !digitStandardFile || digitStandardFile->IsZombie())
    {
        std::cout << "Errore apertura file ROOT"
                  << std::endl;
        return;
    }


    // =============================================
    // 3. RECUPERO DEI TTREE
    // =============================================

    TTree* hitTree = nullptr;
    TTree* kineTree = nullptr;
    TTree* digitMask0Tree = nullptr;
    TTree* digitStandardTree = nullptr;

    hitFile->GetObject("o2sim", hitTree);
    kineFile->GetObject("o2sim", kineTree);

    digitMask0File->GetObject(
        "o2sim", digitMask0Tree
    );

    digitStandardFile->GetObject(
        "o2sim", digitStandardTree
    );

    if (!hitTree || !kineTree ||
        !digitMask0Tree || !digitStandardTree)
    {
        std::cout << "Errore recupero TTree"
                  << std::endl;
        return;
    }


    // =============================================
    // 4. ASSOCIAZIONE DELLE BRANCH
    // =============================================

    std::vector<o2::itsmft::Hit>* hits = nullptr;

    std::vector<o2::MCTrack>* tracks = nullptr;

    std::vector<o2::iotof::Digit>* digitsMask0 =
        nullptr;

    std::vector<o2::iotof::Digit>* digitsStandard =
        nullptr;

    o2::dataformats::IOMCTruthContainerView*
        labelsMask0 = nullptr;

    o2::dataformats::IOMCTruthContainerView*
        labelsStandard = nullptr;

    if (hitTree->SetBranchAddress(
            "TF3Hit", &hits) < 0 ||

        kineTree->SetBranchAddress(
            "MCTrack", &tracks) < 0 ||

        digitMask0Tree->SetBranchAddress(
            "TF3Digit", &digitsMask0) < 0 ||

        digitStandardTree->SetBranchAddress(
            "TF3Digit", &digitsStandard) < 0 ||

        digitMask0Tree->SetBranchAddress(
            "TF3DigitMCTruth", &labelsMask0) < 0 ||

        digitStandardTree->SetBranchAddress(
            "TF3DigitMCTruth", &labelsStandard) < 0)
    {
        std::cout << "Errore associazione branch"
                  << std::endl;
        return;
    }


    // =============================================
    // 5. NUMERO DI EVENTI
    // =============================================

    const int nEvents = hitTree->GetEntries();

    const int nKineEvents = kineTree->GetEntries();

    const int nEntriesMask0 =
        digitMask0Tree->GetEntries();

    const int nEntriesStandard =
        digitStandardTree->GetEntries();

    std::cout << "\n===== EVENTI =====\n";

    std::cout << "Eventi MC: "
              << nEvents << std::endl;

    std::cout << "Eventi Kine: "
              << nKineEvents << std::endl;

    std::cout << "Entry digit mask 0: "
              << nEntriesMask0 << std::endl;

    std::cout << "Entry digit standard: "
              << nEntriesStandard << std::endl;

    if (nEvents <= 0 ||
        nEvents != nKineEvents ||
        nEntriesMask0 <= 0 ||
        nEntriesStandard <= 0)
    {
        std::cout << "Errore numero eventi"
                  << std::endl;
        return;
    }


    // =============================================
    // 6. CONTROLLO DEI COLLISION CONTEXT
    // =============================================

    auto* contextMask0 =
        o2::steer::DigitizationContext::loadFromFile(
            "../Results_mask_0/collisioncontext.root"
        );

    auto* contextStandard =
        o2::steer::DigitizationContext::loadFromFile(
            "../Results_mask_standard/collisioncontext.root"
        );

    if (!contextMask0 || !contextStandard)
    {
        std::cout << "Errore caricamento collision context"
                  << std::endl;
        return;
    }

    const auto& recordsMask0 =
        contextMask0->getEventRecords();

    const auto& recordsStandard =
        contextStandard->getEventRecords();

    const auto& partsMask0 =
        contextMask0->getEventParts();

    const auto& partsStandard =
        contextStandard->getEventParts();

    const int nCollisionsMask0 =
        recordsMask0.size();

    const int nCollisionsStandard =
        recordsStandard.size();

    if (nCollisionsMask0 <= 0 ||
        nCollisionsStandard <= 0 ||
        partsMask0.size() != recordsMask0.size() ||
        partsStandard.size() != recordsStandard.size())
    {
        std::cout << "Collision context non valido"
                  << std::endl;
        return;
    }

    std::cout << "\n===== COLLISION CONTEXT =====\n";

    std::cout << "Collisioni mask 0: "
              << nCollisionsMask0 << std::endl;

    std::cout << "Collisioni standard: "
              << nCollisionsStandard << std::endl;

    // Controllo quali eventi MC sono stati utilizzati
    std::map<int, int> eventsMask0;
    std::map<int, int> eventsStandard;

    int nOtherSourcesMask0 = 0;
    int nOtherSourcesStandard = 0;

    for (const auto& collision : partsMask0)
    {
        for (const auto& part : collision)
        {
            if (part.sourceID == 0)
                eventsMask0[part.entryID]++;
            else
                nOtherSourcesMask0++;
        }
    }

    for (const auto& collision : partsStandard)
    {
        for (const auto& part : collision)
        {
            if (part.sourceID == 0)
                eventsStandard[part.entryID]++;
            else
                nOtherSourcesStandard++;
        }
    }

    // Controllo i tempi delle collisioni
    int nDifferentTimes = 0;
    int nDifferentParts = 0;

    bool sameContext =
        nCollisionsMask0 == nCollisionsStandard;

    if (sameContext)
    {
        for (int i = 0; i < nCollisionsMask0; i++)
        {
            if (recordsMask0[i].getTimeNS() !=
                recordsStandard[i].getTimeNS())
            {
                nDifferentTimes++;
            }

            bool different = false;

            if (partsMask0[i].size() !=
                partsStandard[i].size())
            {
                different = true;
            }
            else
            {
                for (std::size_t j = 0;
                     j < partsMask0[i].size(); j++)
                {
                    if (partsMask0[i][j].entryID !=
                        partsStandard[i][j].entryID ||

                        partsMask0[i][j].sourceID !=
                        partsStandard[i][j].sourceID)
                    {
                        different = true;
                    }
                }
            }

            if (different)
                nDifferentParts++;
        }

        sameContext =
            nDifferentTimes == 0 &&
            nDifferentParts == 0;
    }

    // Verifico che ogni evento MC sia utilizzato
    // esattamente una volta

    bool allEventsMask0 =
        eventsMask0.size() ==
        static_cast<std::size_t>(nEvents) &&
        nOtherSourcesMask0 == 0;

    bool allEventsStandard =
        eventsStandard.size() ==
        static_cast<std::size_t>(nEvents) &&
        nOtherSourcesStandard == 0;

    for (int i = 0; i < nEvents; i++)
    {
        if (eventsMask0.count(i) == 0 ||
            eventsMask0.at(i) != 1)
        {
            allEventsMask0 = false;
        }

        if (eventsStandard.count(i) == 0 ||
            eventsStandard.at(i) != 1)
        {
            allEventsStandard = false;
        }
    }

    std::cout << "Eventi MC distinti mask 0: "
              << eventsMask0.size() << std::endl;

    std::cout << "Eventi MC distinti standard: "
              << eventsStandard.size() << std::endl;

    if (nCollisionsMask0 == nCollisionsStandard)
    {
        std::cout << "Collisioni con tempi differenti: "
                  << nDifferentTimes << std::endl;

        std::cout << "Collisioni con event parts differenti: "
                  << nDifferentParts << std::endl;
    }

    std::cout << "Event parts da altre sorgenti mask 0: "
              << nOtherSourcesMask0 << std::endl;

    std::cout << "Event parts da altre sorgenti standard: "
              << nOtherSourcesStandard << std::endl;

    std::cout << "Stessi eventi MC e stesse molteplicita: "
              << (eventsMask0 == eventsStandard ?
                  "SI" : "NO")
              << std::endl;

    std::cout << "Tutti gli eventi usati una volta mask 0: "
              << (allEventsMask0 ? "SI" : "NO")
              << std::endl;

    std::cout << "Tutti gli eventi usati una volta standard: "
              << (allEventsStandard ? "SI" : "NO")
              << std::endl;

    std::cout << "Collisioni e tempi coincidenti: "
              << (sameContext ? "SI" : "NO")
              << std::endl;

    if (!sameContext)
    {
        std::cout
            << "ATTENZIONE: collision context differenti"
            << std::endl;
    }

    // Il confronto con tutte le hit MC richiede
    // che ogni evento sia utilizzato una volta
    // e che ci sia una collisione per evento MC

    if (!allEventsMask0 || !allEventsStandard ||
        nCollisionsMask0 != nEvents ||
        nCollisionsStandard != nEvents)
    {
        std::cout
            << "Campioni MC non equivalenti: "
            << "verificare la normalizzazione delle hit"
            << std::endl;

        return;
    }


    // =============================================
    // 7. DEFINIZIONE DEGLI ISTOGRAMMI
    // =============================================

    const int nBins = 100;

    const double etaMin = -5.;
    const double etaMax = 5.;

    TH1D* hHitsEta = new TH1D(
        "hHitsEta",
        ";#eta_{particle};Number of hits",
        nBins, etaMin, etaMax
    );

    TH1D* hDigitsMask0Eta = new TH1D(
        "hDigitsMask0Eta",
        ";#eta_{particle};Number of digits",
        nBins, etaMin, etaMax
    );

    TH1D* hDigitsStandardEta = new TH1D(
        "hDigitsStandardEta",
        ";#eta_{particle};Number of digits",
        nBins, etaMin, etaMax
    );

    hHitsEta->SetDirectory(nullptr);
    hDigitsMask0Eta->SetDirectory(nullptr);
    hDigitsStandardEta->SetDirectory(nullptr);

    hHitsEta->Sumw2();
    hDigitsMask0Eta->Sumw2();
    hDigitsStandardEta->Sumw2();


    // =============================================
    // 8. CICLO SULLE HIT E CINEMATICA
    // =============================================

    long long nHitsTotal = 0;
    long long nHitsInvalidTrack = 0;
    long long nHitsInvalidEta = 0;

    // Salvo eta delle tracce di ogni evento MC
    // per utilizzarle successivamente con i digit

    std::vector<std::vector<double>>
        etaTracks(nEvents);

    for (int iEvent = 0; iEvent < nEvents; iEvent++)
    {
        if (hitTree->GetEntry(iEvent) <= 0 ||
            kineTree->GetEntry(iEvent) <= 0 ||
            !hits || !tracks)
        {
            std::cout << "Errore lettura evento MC"
                      << std::endl;
            return;
        }

        // Salvo la cinematica dell'evento
        etaTracks[iEvent].reserve(tracks->size());

        for (const auto& track : *tracks)
        {
            etaTracks[iEvent].push_back(
                track.GetEta()
            );
        }

        // Ciclo sulle hit dell'evento
        for (const auto& hit : *hits)
        {
            int chipID = hit.GetDetectorID();

            // Seleziono solamente l'ITOF
            if (chipID < firstChip ||
                chipID > lastChip)
            {
                continue;
            }

            nHitsTotal++;

            int trackID = hit.GetTrackID();

            // Controllo il Track ID
            if (trackID < 0 ||
                static_cast<std::size_t>(trackID)
                >= tracks->size())
            {
                nHitsInvalidTrack++;
                continue;
            }

            // Recupero eta della particella
            double eta = etaTracks[iEvent][trackID];

            if (!std::isfinite(eta))
            {
                nHitsInvalidEta++;
                continue;
            }

            // Riempio l'istogramma delle hit
            hHitsEta->Fill(eta);
        }

        if ((iEvent + 1) % 50 == 0)
        {
            std::cout << "Eventi MC analizzati: "
                      << iEvent + 1 << "/"
                      << nEvents << std::endl;
        }
    }

    std::cout << "\n===== CONTROLLO HIT =====\n";

    std::cout << "Hit ITOF totali: "
              << nHitsTotal << std::endl;

    std::cout << "Hit con Track ID non valido: "
              << nHitsInvalidTrack << std::endl;

    std::cout << "Hit con eta non valida: "
              << nHitsInvalidEta << std::endl;

    std::cout << "Hit nell'istogramma: "
              << static_cast<long long>(
                  hHitsEta->GetEntries())
              << std::endl;

    std::cout << "Underflow: "
              << hHitsEta->GetBinContent(0)
              << std::endl;

    std::cout << "Overflow: "
              << hHitsEta->GetBinContent(nBins + 1)
              << std::endl;

    if (nHitsTotal !=
        hHitsEta->GetEntries() +
        nHitsInvalidTrack +
        nHitsInvalidEta)
    {
        std::cout << "Errore conteggi hit"
                  << std::endl;
        return;
    }

    std::cout << "Controllo conteggi hit OK"
              << std::endl;


    // =============================================
    // 9. FUNZIONE PER ANALIZZARE I DIGIT
    // =============================================

    auto analyseDigits = [&](
        TTree* digitTree,
        std::vector<o2::iotof::Digit>*& digits,
        o2::dataformats::IOMCTruthContainerView*& labels,
        TH1D* hEta,
        const char* name
    ) -> bool
    {
        // Contatori
        long long nTotal = 0;
        long long nITOF = 0;

        long long nMissingIndex = 0;
        long long nNoLabel = 0;
        long long nOneLabel = 0;
        long long nMultiLabel = 0;

        long long nNoValidLabel = 0;
        long long nAmbiguous = 0;
        long long nInvalidEta = 0;
        long long nFilled = 0;

        // Ciclo sulle entry dei digit
        for (int iEntry = 0;
             iEntry < digitTree->GetEntries();
             iEntry++)
        {
            if (digitTree->GetEntry(iEntry) <= 0 ||
                !digits || !labels)
            {
                std::cout << "Errore lettura digit o labels"
                          << std::endl;
                return false;
            }

            // Recupero le MC labels
            o2::dataformats::ConstMCTruthContainer<
                o2::MCCompLabel> truth;

            labels->copyandflatten(truth);

            nTotal += digits->size();

            std::cout << "\nDigit nel vettore: "
                      << digits->size() << std::endl;

            std::cout << "Indici MC truth: "
                      << truth.getIndexedSize()
                      << std::endl;

            // Ciclo sui digit
            for (std::size_t iDigit = 0;
                 iDigit < digits->size();
                 iDigit++)
            {
                const auto& digit =
                    (*digits)[iDigit];

                int chipID = digit.getChipIndex();

                // Seleziono solamente l'ITOF
                if (chipID < firstChip ||
                    chipID > lastChip)
                {
                    continue;
                }

                nITOF++;

                // Controllo l'indice MC truth
                if (iDigit >= truth.getIndexedSize())
                {
                    nMissingIndex++;
                    continue;
                }

                auto labs = truth.getLabels(iDigit);

                // Controllo se esistono label
                if (labs.size() == 0)
                {
                    nNoLabel++;
                    continue;
                }

                if (labs.size() == 1)
                    nOneLabel++;
                else
                    nMultiLabel++;

                // Salvo le particelle MC distinte
                std::set<std::pair<int, int>>
                    validTracks;

                bool hasInvalidLabel = false;

                // Ciclo sulle label del digit
                for (const auto& lab : labs)
                {
                    if (!lab.isValid() ||
                        lab.getSourceID() != 0)
                    {
                        hasInvalidLabel = true;
                        continue;
                    }

                    int eventID = lab.getEventID();
                    int trackID = lab.getTrackID();

                    // Controllo Event ID
                    if (eventID < 0 ||
                        eventID >= nEvents)
                    {
                        hasInvalidLabel = true;
                        continue;
                    }

                    // Controllo Track ID
                    if (trackID < 0 ||
                        static_cast<std::size_t>(trackID)
                        >= etaTracks[eventID].size())
                    {
                        hasInvalidLabel = true;
                        continue;
                    }

                    validTracks.insert({
                        eventID, trackID
                    });
                }

                // Nessuna associazione valida
                if (validTracks.empty())
                {
                    nNoValidLabel++;
                    continue;
                }

                // Escludo le associazioni ambigue
                if (validTracks.size() > 1 ||
                    hasInvalidLabel)
                {
                    nAmbiguous++;
                    continue;
                }

                // Recupero evento e particella
                int eventID =
                    validTracks.begin()->first;

                int trackID =
                    validTracks.begin()->second;

                // Recupero eta della particella
                double eta =
                    etaTracks[eventID][trackID];

                if (!std::isfinite(eta))
                {
                    nInvalidEta++;
                    continue;
                }

                // Riempio una sola volta per digit
                hEta->Fill(eta);

                nFilled++;
            }
        }

        // Stampo i risultati
        std::cout << "\n===== " << name
                  << " =====\n";

        std::cout << "Digit totali: "
                  << nTotal << std::endl;

        std::cout << "Digit ITOF: "
                  << nITOF << std::endl;

        std::cout << "Digit senza indice MC truth: "
                  << nMissingIndex << std::endl;

        std::cout << "Digit senza label: "
                  << nNoLabel << std::endl;

        std::cout << "Digit con una label: "
                  << nOneLabel << std::endl;

        std::cout << "Digit con piu label: "
                  << nMultiLabel << std::endl;

        std::cout << "Digit senza label valida: "
                  << nNoValidLabel << std::endl;

        std::cout << "Digit ambigui o incompleti: "
                  << nAmbiguous << std::endl;

        std::cout << "Digit con eta non valida: "
                  << nInvalidEta << std::endl;

        std::cout << "Digit inseriti nell'istogramma: "
                  << nFilled << std::endl;

        std::cout << "Underflow: "
                  << hEta->GetBinContent(0)
                  << std::endl;

        std::cout << "Overflow: "
                  << hEta->GetBinContent(nBins + 1)
                  << std::endl;

        if (nITOF > 0)
        {
            std::cout << "Percentuale digit associati: "
                      << 100. * nFilled / nITOF
                      << "%" << std::endl;
        }

        // Controllo dei conteggi
        long long sum =
            nMissingIndex +
            nNoLabel +
            nNoValidLabel +
            nAmbiguous +
            nInvalidEta +
            nFilled;

        if (nITOF != sum ||
            hEta->GetEntries() != nFilled ||
            nITOF != nMissingIndex + nNoLabel +
                     nOneLabel + nMultiLabel)
        {
            std::cout << "Errore conteggi digit"
                      << std::endl;
            return false;
        }

        std::cout << "Controllo conteggi digit OK"
                  << std::endl;

        return true;
    };


    // =============================================
    // 10. ANALISI DELLE DUE DIGITIZZAZIONI
    // =============================================

    if (!analyseDigits(
            digitMask0Tree,
            digitsMask0,
            labelsMask0,
            hDigitsMask0Eta,
            "DIGIT MASK 0"))
    {
        return;
    }

    if (!analyseDigits(
            digitStandardTree,
            digitsStandard,
            labelsStandard,
            hDigitsStandardEta,
            "DIGIT MASK STANDARD"))
    {
        return;
    }


    // =============================================
    // 11. NORMALIZZAZIONE DEL RATE
    // =============================================

    const double deltaEta =
        hHitsEta->GetBinWidth(1);

    // Creo copie degli istogrammi originali
    TH1D* hRateHitsEta =
        (TH1D*)hHitsEta->Clone("hRateHitsEta");

    TH1D* hRateDigitsMask0Eta =
        (TH1D*)hDigitsMask0Eta->Clone(
            "hRateDigitsMask0Eta"
        );

    TH1D* hRateDigitsStandardEta =
        (TH1D*)hDigitsStandardEta->Clone(
            "hRateDigitsStandardEta"
        );

    hRateHitsEta->SetDirectory(nullptr);
    hRateDigitsMask0Eta->SetDirectory(nullptr);
    hRateDigitsStandardEta->SetDirectory(nullptr);

    // Normalizzazione per:
    // - Numero di collisioni
    // - Interaction rate
    // - Larghezza del bin
    // - Area attiva totale ITOF

    hRateHitsEta->Scale(
        interactionRate /
        (nEvents * deltaEta * totalArea)
    );

    hRateDigitsMask0Eta->Scale(
        interactionRate /
        (nCollisionsMask0 * deltaEta * totalArea)
    );

    hRateDigitsStandardEta->Scale(
        interactionRate /
        (nCollisionsStandard * deltaEta * totalArea)
    );

    std::cout << "\n===== NORMALIZZAZIONE =====\n";

    std::cout << "Interaction rate: "
              << interactionRate << " Hz"
              << std::endl;

    std::cout << "Delta eta: "
              << deltaEta << std::endl;

    std::cout << "Area totale ITOF: "
              << totalArea << " cm2"
              << std::endl;

    std::cout << "Fattore normalizzazione hit: "
              << interactionRate /
                 (nEvents * deltaEta * totalArea)
              << std::endl;

    // Integrale delle distribuzioni normalizzate
    // nei bin ordinari: rate medio sull'intera area

    std::cout << "Rate medio hit: "
              << hRateHitsEta->Integral(1, nBins, "width")
              << " Hz/cm2" << std::endl;

    std::cout << "Rate medio digit mask 0: "
              << hRateDigitsMask0Eta->Integral(
                     1, nBins, "width")
              << " Hz/cm2" << std::endl;

    std::cout << "Rate medio digit standard: "
              << hRateDigitsStandardEta->Integral(
                     1, nBins, "width")
              << " Hz/cm2" << std::endl;


    // =============================================
    // 12. STILE DEGLI ISTOGRAMMI
    // =============================================

    hRateHitsEta->SetLineColor(kGreen + 2);

    hRateDigitsMask0Eta->SetLineColor(kRed);

    hRateDigitsStandardEta->SetLineColor(kBlue);

    hRateHitsEta->SetLineWidth(2);
    hRateDigitsMask0Eta->SetLineWidth(2);
    hRateDigitsStandardEta->SetLineWidth(2);

    double yMax = std::max({
        hRateHitsEta->GetMaximum(),
        hRateDigitsMask0Eta->GetMaximum(),
        hRateDigitsStandardEta->GetMaximum()
    });


    // =============================================
    // 13. CREAZIONE DEL GRAFICO
    // =============================================

    TCanvas* cCompare = new TCanvas(
        "cCompare",
        "Hit and digit rate vs particle eta",
        1100, 800
    );

    cCompare->SetTicks(1, 1);
    cCompare->SetLeftMargin(0.15);
    cCompare->SetBottomMargin(0.12);

    // Titolo degli assi
    const char* rateTitle =
        ";#eta_{particle};(1/A_{ITOF}) dR/d#eta (Hz/cm^{2})";

    hRateHitsEta->SetTitle(rateTitle);
    hRateDigitsMask0Eta->SetTitle(rateTitle);
    hRateDigitsStandardEta->SetTitle(rateTitle);

    // Intervallo visualizzato dell'asse X
    hRateHitsEta->GetXaxis()->SetRangeUser(
        -2.5, 2.5
    );

    hRateHitsEta->SetMinimum(0.);

    hRateHitsEta->SetMaximum(
        1.15 * std::max(yMax, 1.)
    );

    hRateHitsEta->GetYaxis()->SetTitleOffset(1.5);

    // Disegno le tre distribuzioni
    hRateHitsEta->Draw("HIST");

    hRateDigitsMask0Eta->Draw("HIST SAME");

    hRateDigitsStandardEta->Draw("HIST SAME");


    // =============================================
    // 14. LEGENDA
    // =============================================

    TLegend* leg = new TLegend(
        0.60, 0.72, 0.88, 0.88
    );

    leg->SetBorderSize(0);
    leg->SetFillStyle(0);

    leg->AddEntry(
        hRateHitsEta,
        "MC hits",
        "l"
    );

    leg->AddEntry(
        hRateDigitsMask0Eta,
        "Digits mask = 0",
        "l"
    );

    leg->AddEntry(
        hRateDigitsStandardEta,
        "Digits standard",
        "l"
    );

    leg->Draw();

    cCompare->Modified();
    cCompare->Update();


    // =============================================
    // 15. SALVATAGGIO DEL GRAFICO
    // =============================================

    cCompare->SaveAs(
        "CompareHitDigitParticleEta.pdf"
    );


    // =============================================
    // 16. SALVATAGGIO DEL FILE ROOT
    // =============================================

    TFile* outFile = TFile::Open(
        "CompareHitDigitParticleEta.root",
        "RECREATE"
    );

    if (!outFile || outFile->IsZombie())
    {
        std::cout << "Errore apertura file output"
                  << std::endl;
        return;
    }

    outFile->cd();

    // Istogrammi originali dei conteggi
    hHitsEta->Write();
    hDigitsMask0Eta->Write();
    hDigitsStandardEta->Write();

    // Istogrammi normalizzati
    hRateHitsEta->Write();
    hRateDigitsMask0Eta->Write();
    hRateDigitsStandardEta->Write();

    // Canvas finale
    cCompare->Write();

    outFile->Close();


    // =============================================
    // 17. CHIUSURA DEI FILE
    // =============================================

    hitFile->Close();
    kineFile->Close();
    digitMask0File->Close();
    digitStandardFile->Close();

    std::cout << "\n===== ANALISI TERMINATA =====\n";
}