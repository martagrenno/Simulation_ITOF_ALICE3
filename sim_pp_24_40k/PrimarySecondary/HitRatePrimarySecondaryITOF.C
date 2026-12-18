
#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TGeoManager.h>

#include "ITSMFTSimulation/Hit.h"
#include "SimulationDataFormat/MCTrack.h"
#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "MathUtils/Utils.h"

#include <iostream>
#include <vector>
#include <cmath>
#include <map>
#include <tuple>
#include <set>
#include <algorithm>
#include <array>

void HitRatePrimarySecondaryITOF(double interactionRate = 100000.)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Carico la geometria
    if (!TGeoManager::Import("o2sim_geometry.root")) {
        std::cout << "Errore caricamento geometria" << std::endl;
        return;
    }

    auto* geom = o2::iotof::GeometryTGeo::Instance();

    geom->fillMatrixCache(
        o2::math_utils::bit2Mask(
            o2::math_utils::TransformType::L2G
        )
    );

    const int nChips = geom->getITOFNumberOfChips();
    const int firstChip = geom->getIOTOFFirstChipIndex(0);
    const int lastChip = firstChip + nChips - 1;

    // Area attiva del chip
    const auto& specs =
        o2::iotof::ChipSpecificsParam::Instance();

    const double sizeX = specs.ActiveMatrixSizeRows();
    const double sizeZ = specs.ActiveMatrixSizeCols();
    const double chipArea = sizeX * sizeZ;

    if (nChips <= 0 || chipArea <= 0 || interactionRate <= 0) {
        std::cout << "Parametri non validi" << std::endl;
        return;
    }

    std::cout << "Numero chip ITOF: " << nChips << std::endl;
    std::cout << "Area attiva chip: " << chipArea
              << " cm2" << std::endl;

    // Apro i file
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

    const int nEvents = hitTree->GetEntries();

    if (nEvents <= 0 || nEvents != kineTree->GetEntries()) {
        std::cout << "Numero eventi non valido" << std::endl;
        return;
    }

    // Istogrammi delle hit per chip
    TH1D* hHitsTotal = new TH1D(
        "hHitsTotal", ";Chip ID;Number of hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    TH1D* hHitsPrimary = new TH1D(
        "hHitsPrimary", ";Chip ID;Number of hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    TH1D* hHitsSecondary = new TH1D(
        "hHitsSecondary", ";Chip ID;Number of hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    TH1D* hHitsInvalid = new TH1D(
        "hHitsInvalid", ";Chip ID;Number of hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    for (auto* h : {hHitsTotal, hHitsPrimary,
                    hHitsSecondary, hHitsInvalid})
    {
        h->SetDirectory(nullptr);
        h->Sumw2();
    }

    long long nHitsTotal = 0;
    long long nHitsPrimary = 0;
    long long nHitsSecondary = 0;
    long long nInvalid = 0;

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

            if (chipID < firstChip || chipID > lastChip)
                continue;

            nHitsTotal++;
            hHitsTotal->Fill(chipID);

            int trackID = hit.GetTrackID();

            // Controllo il Track ID
            if (trackID < 0 ||
                static_cast<std::size_t>(trackID) >= tracks->size())
            {
                nInvalid++;
                hHitsInvalid->Fill(chipID);
                continue;
            }

            const auto& track = (*tracks)[trackID];

            // Distinguo primari e secondari
            if (track.isPrimary())
            {
                nHitsPrimary++;
                hHitsPrimary->Fill(chipID);
            }
            else
            {
                nHitsSecondary++;
                hHitsSecondary->Fill(chipID);
            }
        }
    }

    // Controllo i conteggi
    if (nHitsTotal != nHitsPrimary + nHitsSecondary + nInvalid) {
        std::cout << "Errore nei conteggi" << std::endl;
        return;
    }

    // Controllo i conteggi per ogni chip
    for (int i = 1; i <= nChips; i++)
    {
        double total = hHitsTotal->GetBinContent(i);

        double sum = hHitsPrimary->GetBinContent(i)
                   + hHitsSecondary->GetBinContent(i)
                   + hHitsInvalid->GetBinContent(i);

        if (total != sum) {
            std::cout << "Errore nel bin " << i << std::endl;
            return;
        }
    }

    // Calcolo il rate per chip
    const double normalization = interactionRate / nEvents;

    TH1D* hHitRateTotal =
        (TH1D*)hHitsTotal->Clone("hHitRateTotal");

    TH1D* hHitRatePrimary =
        (TH1D*)hHitsPrimary->Clone("hHitRatePrimary");

    TH1D* hHitRateSecondary =
        (TH1D*)hHitsSecondary->Clone("hHitRateSecondary");

    TH1D* hHitRateInvalid =
        (TH1D*)hHitsInvalid->Clone("hHitRateInvalid");

    for (auto* h : {hHitRateTotal, hHitRatePrimary,
                    hHitRateSecondary, hHitRateInvalid})
    {
        h->SetDirectory(nullptr);
        h->Scale(normalization);
        h->SetTitle(";Chip ID;Hit rate (Hz)");
        h->SetLineWidth(2);
    }

    hHitRateTotal->SetLineColor(kBlack);
    hHitRatePrimary->SetLineColor(kBlue);
    hHitRateSecondary->SetLineColor(kRed);
    hHitRateInvalid->SetLineColor(kGreen + 2);

    // Grafico del rate per chip
    TCanvas* c1 = new TCanvas(
        "c1", "Hit rate per chip", 1200, 700
    );

    c1->SetTicks(1, 1);

    hHitRateTotal->SetMinimum(0);
    hHitRateTotal->SetMaximum(
        1.15 * hHitRateTotal->GetMaximum()
    );

    hHitRateTotal->Draw("HIST");
    hHitRatePrimary->Draw("HIST SAME");
    hHitRateSecondary->Draw("HIST SAME");

    TLegend* leg1 = new TLegend(0.65, 0.72, 0.88, 0.88);

    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);

    leg1->AddEntry(hHitRateTotal, "Total", "l");
    leg1->AddEntry(hHitRatePrimary, "Primary", "l");
    leg1->AddEntry(hHitRateSecondary, "Secondary", "l");

    if (nInvalid > 0) {
        hHitRateInvalid->Draw("HIST SAME");
        leg1->AddEntry(hHitRateInvalid, "Unclassified", "l");
    }

    leg1->Draw();

    c1->SaveAs("HitRatePrimarySecondaryITOF.pdf");

    // Struttura per salvare i dati dei chip
    struct ChipData
    {
        double eta;
        double total;
        double primary;
        double secondary;
        double invalid;
        int stave;
    };

    using GroupKey = std::tuple<int, int, int, int>;

    std::map<GroupKey, std::vector<ChipData>> groups;
    std::set<int> staveIDs;

    // Ciclo sui chip
    for (int chipID = firstChip; chipID <= lastChip; chipID++)
    {
        // Coordinate globali del centro del chip
        const o2::math_utils::Point3D<float> local(0.f, 0.f, 0.f);

        const auto global =
            geom->getMatrixL2G(chipID) * local;

        double x = global.X();
        double y = global.Y();
        double z = global.Z();

        double r = std::sqrt(x*x + y*y);

        if (r <= 0) {
            std::cout << "Raggio non valido: " << chipID << std::endl;
            return;
        }

        double eta = std::asinh(z / r);

        if (!std::isfinite(eta)) {
            std::cout << "Eta non valida: " << chipID << std::endl;
            return;
        }

        int bin = chipID - firstChip + 1;

        // Normalizzazione per area
        double densityTotal =
            hHitRateTotal->GetBinContent(bin) / chipArea;

        double densityPrimary =
            hHitRatePrimary->GetBinContent(bin) / chipArea;

        double densitySecondary =
            hHitRateSecondary->GetBinContent(bin) / chipArea;

        double densityInvalid =
            hHitRateInvalid->GetBinContent(bin) / chipArea;

        // Recupero gli indici geometrici
        int layer, stave, substave, module, chip;

        if (!geom->getIOTOFChipId(
                chipID, layer, stave, substave, module, chip))
        {
            std::cout << "Errore geometria chip: "
                      << chipID << std::endl;
            return;
        }

        // Raggruppo i chip corrispondenti delle stave
        GroupKey key =
            std::make_tuple(layer, substave, module, chip);

        groups[key].push_back({
            eta,
            densityTotal,
            densityPrimary,
            densitySecondary,
            densityInvalid,
            stave
        });

        staveIDs.insert(stave);
    }

    // Grafici delle medie in eta
    TGraphErrors* gMeanHitDensityEtaTotal = new TGraphErrors();
    TGraphErrors* gMeanHitDensityEtaPrimary = new TGraphErrors();
    TGraphErrors* gMeanHitDensityEtaSecondary = new TGraphErrors();
    TGraphErrors* gMeanHitDensityEtaInvalid = new TGraphErrors();

    gMeanHitDensityEtaTotal->SetName(
        "gMeanHitDensityEtaTotal"
    );

    gMeanHitDensityEtaPrimary->SetName(
        "gMeanHitDensityEtaPrimary"
    );

    gMeanHitDensityEtaSecondary->SetName(
        "gMeanHitDensityEtaSecondary"
    );

    gMeanHitDensityEtaInvalid->SetName(
        "gMeanHitDensityEtaInvalid"
    );

    int point = 0;
    int nBadGroups = 0;

    // Media sulle stave
    for (const auto& entry : groups)
    {
        const auto& chips = entry.second;
        int n = chips.size();

        std::set<int> groupStaves;

        double meanEta = 0.;
        double meanTotal = 0.;
        double meanPrimary = 0.;
        double meanSecondary = 0.;
        double meanInvalid = 0.;

        double etaMin = chips.front().eta;
        double etaMax = chips.front().eta;

        for (const auto& c : chips)
        {
            meanEta += c.eta;
            meanTotal += c.total;
            meanPrimary += c.primary;
            meanSecondary += c.secondary;
            meanInvalid += c.invalid;

            groupStaves.insert(c.stave);

            etaMin = std::min(etaMin, c.eta);
            etaMax = std::max(etaMax, c.eta);
        }

        // Controllo che ci sia un chip per stave
        if (chips.size() != staveIDs.size() ||
            groupStaves.size() != staveIDs.size() ||
            etaMax - etaMin > 1e-5)
        {
            nBadGroups++;
        }

        meanEta /= n;
        meanTotal /= n;
        meanPrimary /= n;
        meanSecondary /= n;
        meanInvalid /= n;

        // Deviazione standard
        double sigmaTotal = 0.;
        double sigmaPrimary = 0.;
        double sigmaSecondary = 0.;
        double sigmaInvalid = 0.;

        for (const auto& c : chips)
        {
            sigmaTotal += std::pow(c.total - meanTotal, 2);
            sigmaPrimary += std::pow(c.primary - meanPrimary, 2);
            sigmaSecondary += std::pow(c.secondary - meanSecondary, 2);
            sigmaInvalid += std::pow(c.invalid - meanInvalid, 2);
        }

        // Errore sulla media
        double errTotal = 0.;
        double errPrimary = 0.;
        double errSecondary = 0.;
        double errInvalid = 0.;

        if (n > 1)
        {
            errTotal = std::sqrt(sigmaTotal / (n - 1))
                     / std::sqrt(n);

            errPrimary = std::sqrt(sigmaPrimary / (n - 1))
                       / std::sqrt(n);

            errSecondary = std::sqrt(sigmaSecondary / (n - 1))
                         / std::sqrt(n);

            errInvalid = std::sqrt(sigmaInvalid / (n - 1))
                       / std::sqrt(n);
        }

        // Riempio i grafici
        gMeanHitDensityEtaTotal->SetPoint(
            point, meanEta, meanTotal
        );

        gMeanHitDensityEtaTotal->SetPointError(
            point, 0., errTotal
        );

        gMeanHitDensityEtaPrimary->SetPoint(
            point, meanEta, meanPrimary
        );

        gMeanHitDensityEtaPrimary->SetPointError(
            point, 0., errPrimary
        );

        gMeanHitDensityEtaSecondary->SetPoint(
            point, meanEta, meanSecondary
        );

        gMeanHitDensityEtaSecondary->SetPointError(
            point, 0., errSecondary
        );

        gMeanHitDensityEtaInvalid->SetPoint(
            point, meanEta, meanInvalid
        );

        gMeanHitDensityEtaInvalid->SetPointError(
            point, 0., errInvalid
        );

        point++;
    }

    std::cout << "\nNumero stave: " << staveIDs.size() << std::endl;
    std::cout << "Numero gruppi: " << groups.size() << std::endl;
    std::cout << "Gruppi inconsistenti: " << nBadGroups << std::endl;

    if (nBadGroups > 0 ||
        staveIDs.size() != 28 ||
        groups.size() != 84) {
        std::cout << "Controllo gruppi geometrici fallito" << std::endl;
        return;
    }

    // Stile dei grafici
    gMeanHitDensityEtaTotal->SetMarkerColor(kBlack);
    gMeanHitDensityEtaTotal->SetLineColor(kBlack);
    gMeanHitDensityEtaTotal->SetMarkerStyle(20);

    gMeanHitDensityEtaPrimary->SetMarkerColor(kBlue);
    gMeanHitDensityEtaPrimary->SetLineColor(kBlue);
    gMeanHitDensityEtaPrimary->SetMarkerStyle(21);

    gMeanHitDensityEtaSecondary->SetMarkerColor(kRed);
    gMeanHitDensityEtaSecondary->SetLineColor(kRed);
    gMeanHitDensityEtaSecondary->SetMarkerStyle(22);

    gMeanHitDensityEtaInvalid->SetMarkerColor(kGreen + 2);
    gMeanHitDensityEtaInvalid->SetLineColor(kGreen + 2);
    gMeanHitDensityEtaInvalid->SetMarkerStyle(23);

    // Ordino i punti e calcolo il massimo
    double yMax = 0.;

    for (auto* g : {gMeanHitDensityEtaTotal,
                    gMeanHitDensityEtaPrimary,
                    gMeanHitDensityEtaSecondary,
                    gMeanHitDensityEtaInvalid})
    {
        g->Sort();
        g->SetMarkerSize(0.9);

        for (int i = 0; i < g->GetN(); i++)
        {
            double eta, rate;
            g->GetPoint(i, eta, rate);

            yMax = std::max(
                yMax, rate + g->GetErrorY(i)
            );
        }
    }

    // Grafico finale in eta
    TCanvas* c2 = new TCanvas(
        "c2", "Hit rate density vs eta", 1000, 750
    );

    c2->SetTicks(1, 1);
    c2->SetLeftMargin(0.15);
    c2->SetBottomMargin(0.12);

    auto* frame = c2->DrawFrame(-2., 0., 2., 1.15*yMax);

    frame->SetTitle(";#eta;Mean hit rate (Hz/cm^{2})");
    frame->GetYaxis()->SetTitleOffset(1.5);

    gMeanHitDensityEtaTotal->Draw("P SAME");
    gMeanHitDensityEtaPrimary->Draw("P SAME");
    gMeanHitDensityEtaSecondary->Draw("P SAME");

    TLegend* leg2 = new TLegend(0.60, 0.17, 0.88, 0.35);

    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);

    leg2->AddEntry(gMeanHitDensityEtaTotal, "Total", "pe");
    leg2->AddEntry(gMeanHitDensityEtaPrimary, "Primary", "pe");
    leg2->AddEntry(gMeanHitDensityEtaSecondary, "Secondary", "pe");

    if (nInvalid > 0) {
        gMeanHitDensityEtaInvalid->Draw("P SAME");
        leg2->AddEntry(gMeanHitDensityEtaInvalid, "Unclassified", "pe");
    }

    leg2->Draw();

    c2->SaveAs("HitRatePrimarySecondaryVsEta.pdf");

    // Risultati
    std::cout << "\nNumero eventi: " << nEvents << std::endl;
    std::cout << "Interaction rate: "
              << interactionRate << " Hz" << std::endl;

    std::cout << "Normalizzazione: "
              << normalization << std::endl;

    std::cout << "\nHit totali: " << nHitsTotal << std::endl;
    std::cout << "Hit primarie: " << nHitsPrimary << std::endl;
    std::cout << "Hit secondarie: " << nHitsSecondary << std::endl;
    std::cout << "Hit non classificate: " << nInvalid << std::endl;

    std::cout << "\nHit totali per collisione: "
              << double(nHitsTotal) / nEvents << std::endl;

    std::cout << "Hit primarie per collisione: "
              << double(nHitsPrimary) / nEvents << std::endl;

    std::cout << "Hit secondarie per collisione: "
              << double(nHitsSecondary) / nEvents << std::endl;

    if (nHitsTotal > 0)
    {
        std::cout << "\nPercentuale primarie: "
                  << 100. * nHitsPrimary / nHitsTotal
                  << "%" << std::endl;

        std::cout << "Percentuale secondarie: "
                  << 100. * nHitsSecondary / nHitsTotal
                  << "%" << std::endl;
    }

    std::cout << "\nRate density medio totale: "
              << hHitRateTotal->Integral() / (nChips * chipArea)
              << " Hz/cm2" << std::endl;

    std::cout << "Rate density medio primari: "
              << hHitRatePrimary->Integral() / (nChips * chipArea)
              << " Hz/cm2" << std::endl;

    std::cout << "Rate density medio secondari: "
              << hHitRateSecondary->Integral() / (nChips * chipArea)
              << " Hz/cm2" << std::endl;

    std::cout << "\nControllo conteggi OK" << std::endl;

    // Salvo tutto nel file ROOT
    TFile* outFile = TFile::Open(
        "HitRatePrimarySecondaryITOF.root", "RECREATE"
    );

    if (!outFile || outFile->IsZombie()) {
        std::cout << "Errore apertura file output" << std::endl;
        return;
    }

    outFile->cd();

    hHitsTotal->Write();
    hHitsPrimary->Write();
    hHitsSecondary->Write();
    hHitsInvalid->Write();

    hHitRateTotal->Write();
    hHitRatePrimary->Write();
    hHitRateSecondary->Write();
    hHitRateInvalid->Write();

    gMeanHitDensityEtaTotal->Write();
    gMeanHitDensityEtaPrimary->Write();
    gMeanHitDensityEtaSecondary->Write();
    gMeanHitDensityEtaInvalid->Write();

    c1->Write();
    c2->Write();

    outFile->Close();
    hitFile->Close();
    kineFile->Close();
}
