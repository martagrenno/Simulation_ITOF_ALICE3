#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TGeoManager.h>
#include <TGraphErrors.h>
#include <TMCProcess.h>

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

void HitRateDecayITOF(double interactionRate = 100000.)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Carico la geometria
    if (!TGeoManager::Import("../o2sim_geometry.root")) {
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

    // Calcolo l'area attiva del chip
    const auto& specs = o2::iotof::ChipSpecificsParam::Instance();

    double chipArea =
        specs.ActiveMatrixSizeRows() *
        specs.ActiveMatrixSizeCols();

    if (nChips <= 0 || chipArea <= 0 || interactionRate <= 0) {
        std::cout << "Parametri non validi" << std::endl;
        return;
    }

    // Apro i file
    TFile* hitFile = TFile::Open("../o2sim_HitsTF3.root");
    TFile* kineFile = TFile::Open("../o2sim_Kine.root");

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

    // Numero di eventi
    const int nEvents = hitTree->GetEntries();

    if (nEvents <= 0 || nEvents != kineTree->GetEntries()) {
        std::cout << "Numero eventi non valido" << std::endl;
        return;
    }

    // Contatori
    long long nHitsTotal = 0;
    long long nHitsPrimary = 0;
    long long nHitsDecay = 0;
    long long nHitsNonDecay = 0;
    long long nInvalid = 0;

    // Istogrammi
    TH1D* hHitsTotal = new TH1D(
        "hHitsTotal",
        ";Chip ID;Number of hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    TH1D* hHitsPrimary = new TH1D(
        "hHitsPrimary",
        ";Chip ID;Number of primary hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    TH1D* hHitsDecay = new TH1D(
        "hHitsDecay",
        ";Chip ID;Number of decay hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    TH1D* hHitsNonDecay = new TH1D(
        "hHitsNonDecay",
        ";Chip ID;Number of non-decay hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    TH1D* hHitsInvalid = new TH1D(
        "hHitsInvalid",
        ";Chip ID;Number of unclassified hits",
        nChips, firstChip - 0.5, lastChip + 0.5
    );

    for (auto* h : {hHitsTotal, hHitsPrimary,
                    hHitsDecay, hHitsNonDecay, hHitsInvalid}) {
        h->SetDirectory(nullptr);
        h->Sumw2();
    }

    // Ciclo sugli eventi
    for (int iEvent = 0; iEvent < nEvents; iEvent++) {
        if (hitTree->GetEntry(iEvent) <= 0 ||
            kineTree->GetEntry(iEvent) <= 0 ||
            !hits || !tracks) {
            std::cout << "Errore lettura evento" << std::endl;
            return;
        }

        for (const auto& hit : *hits) {
            int chipID = hit.GetDetectorID();

            if (chipID < firstChip || chipID > lastChip)
                continue;

            nHitsTotal++;
            hHitsTotal->Fill(chipID);

            int trackID = hit.GetTrackID();

            if (trackID < 0 ||
                static_cast<std::size_t>(trackID) >= tracks->size()) {
                nInvalid++;
                hHitsInvalid->Fill(chipID);
                continue;
            }

            const auto& track = (*tracks)[trackID];

            if (track.isPrimary()) {
                nHitsPrimary++;
                hHitsPrimary->Fill(chipID);
            } else {
                int process = track.getProcess();

                if (process == TMCProcess::kPDecay) {
                    nHitsDecay++;
                    hHitsDecay->Fill(chipID);
                } else {
                    nHitsNonDecay++;
                    hHitsNonDecay->Fill(chipID);
                }
            }
        }
    }

    // Controlli
    if (nHitsTotal != nHitsPrimary + nHitsDecay + nHitsNonDecay + nInvalid) {
        std::cout << "Errore nei conteggi" << std::endl;
        return;
    }

    if (hHitsTotal->Integral() != nHitsTotal ||
        hHitsPrimary->Integral() != nHitsPrimary ||
        hHitsDecay->Integral() != nHitsDecay ||
        hHitsNonDecay->Integral() != nHitsNonDecay ||
        hHitsInvalid->Integral() != nInvalid) {
        std::cout << "Errore negli istogrammi" << std::endl;
        return;
    }

    for (int bin = 1; bin <= nChips; bin++) {
        double total = hHitsTotal->GetBinContent(bin);

        double sum = hHitsPrimary->GetBinContent(bin)
                   + hHitsDecay->GetBinContent(bin)
                   + hHitsNonDecay->GetBinContent(bin)
                   + hHitsInvalid->GetBinContent(bin);

        if (total != sum) {
            std::cout << "Errore nel bin " << bin << std::endl;
            return;
        }
    }

    std::cout << "Controllo conteggi OK" << std::endl;
    std::cout << "Controllo istogrammi OK" << std::endl;

    // Hit per collisione
    double meanHitsTotal = double(nHitsTotal) / nEvents;
    double meanHitsPrimary = double(nHitsPrimary) / nEvents;
    double meanHitsDecay = double(nHitsDecay) / nEvents;
    double meanHitsNonDecay = double(nHitsNonDecay) / nEvents;

    // Normalizzazione
    double normalization = interactionRate / nEvents;

    // Istogrammi di rate
    TH1D* hRateTotal = (TH1D*)hHitsTotal->Clone("hRateTotal");
    TH1D* hRatePrimary = (TH1D*)hHitsPrimary->Clone("hRatePrimary");
    TH1D* hRateDecay = (TH1D*)hHitsDecay->Clone("hRateDecay");
    TH1D* hRateNonDecay = (TH1D*)hHitsNonDecay->Clone("hRateNonDecay");
    TH1D* hRateInvalid = (TH1D*)hHitsInvalid->Clone("hRateInvalid");

    for (auto* h : {hRateTotal, hRatePrimary,
                    hRateDecay, hRateNonDecay, hRateInvalid}) {
        h->SetDirectory(nullptr);
        h->Scale(normalization);
        h->SetTitle(";Chip ID;Hit rate (Hz)");
        h->SetLineWidth(2);
    }

    hRateTotal->SetLineColor(kBlack);
    hRatePrimary->SetLineColor(kBlue);
    hRateDecay->SetLineColor(kRed);
    hRateNonDecay->SetLineColor(kGreen + 2);
    hRateInvalid->SetLineColor(kGray + 2);

    // Grafico rate per chip
    TCanvas* c1 = new TCanvas(
        "c1", "Hit rate per chip", 1200, 750
    );

    hRateTotal->SetMinimum(0.);
    hRateTotal->SetMaximum(1.15 * hRateTotal->GetMaximum());

    hRateTotal->Draw("HIST");
    hRatePrimary->Draw("HIST SAME");
    hRateDecay->Draw("HIST SAME");
    hRateNonDecay->Draw("HIST SAME");

    TLegend* leg1 = new TLegend(0.55, 0.65, 0.88, 0.88);
    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);

    leg1->AddEntry(hRateTotal, "Total", "l");
    leg1->AddEntry(hRatePrimary, "Primary", "l");
    leg1->AddEntry(hRateDecay, "Decay secondaries", "l");
    leg1->AddEntry(hRateNonDecay, "Non-decay secondaries", "l");

    if (nInvalid > 0) {
        hRateInvalid->Draw("HIST SAME");
        leg1->AddEntry(hRateInvalid, "Unclassified", "l");
    }

    leg1->Draw();

    c1->SaveAs("HitRateDecayPerChip_LogY.pdf");

    // Struttura per i dati di ogni chip
    struct ChipData {
        double eta;
        double total;
        double primary;
        double decay;
        double nonDecay;
        double invalid;
        int stave;
    };

    using GroupKey = std::tuple<int, int, int, int>;

    std::map<GroupKey, std::vector<ChipData>> groups;
    std::set<int> staveIDs;

    // Ciclo sui chip
    for (int chipID = firstChip; chipID <= lastChip; chipID++) {
        const o2::math_utils::Point3D<float> local(0.f, 0.f, 0.f);
        const auto global = geom->getMatrixL2G(chipID) * local;

        double x = global.X();
        double y = global.Y();
        double z = global.Z();

        double r = std::hypot(x, y);

        if (r <= 0) {
            std::cout << "Raggio non valido" << std::endl;
            return;
        }

        double eta = std::asinh(z / r);

        if (!std::isfinite(eta)) {
            std::cout << "Eta non valida" << std::endl;
            return;
        }

        int bin = chipID - firstChip + 1;

        double densityTotal = hRateTotal->GetBinContent(bin) / chipArea;
        double densityPrimary = hRatePrimary->GetBinContent(bin) / chipArea;
        double densityDecay = hRateDecay->GetBinContent(bin) / chipArea;
        double densityNonDecay = hRateNonDecay->GetBinContent(bin) / chipArea;
        double densityInvalid = hRateInvalid->GetBinContent(bin) / chipArea;

        int layer, stave, substave, module, chip;

        if (!geom->getIOTOFChipId(
                chipID, layer, stave, substave, module, chip)) {
            std::cout << "Errore geometria chip" << std::endl;
            return;
        }

        GroupKey key = std::make_tuple(layer, substave, module, chip);

        groups[key].push_back({
            eta,
            densityTotal,
            densityPrimary,
            densityDecay,
            densityNonDecay,
            densityInvalid,
            stave
        });

        staveIDs.insert(stave);
    }

    // Grafici in eta
    TGraphErrors* gTotal = new TGraphErrors();
    TGraphErrors* gPrimary = new TGraphErrors();
    TGraphErrors* gDecay = new TGraphErrors();
    TGraphErrors* gNonDecay = new TGraphErrors();
    TGraphErrors* gInvalid = new TGraphErrors();

    gTotal->SetName("gTotal");
    gPrimary->SetName("gPrimary");
    gDecay->SetName("gDecay");
    gNonDecay->SetName("gNonDecay");
    gInvalid->SetName("gInvalid");

    int point = 0;

    for (const auto& entry : groups) {
        const auto& chips = entry.second;

        int n = chips.size();
        std::set<int> groupStaves;

        double etaMin = chips.front().eta;
        double etaMax = chips.front().eta;

        double meanEta = 0.;
        double meanTotal = 0.;
        double meanPrimary = 0.;
        double meanDecay = 0.;
        double meanNonDecay = 0.;
        double meanInvalid = 0.;

        for (const auto& c : chips) {
            meanEta += c.eta;
            meanTotal += c.total;
            meanPrimary += c.primary;
            meanDecay += c.decay;
            meanNonDecay += c.nonDecay;
            meanInvalid += c.invalid;

            groupStaves.insert(c.stave);

            etaMin = std::min(etaMin, c.eta);
            etaMax = std::max(etaMax, c.eta);
        }

        if (n != 28 || groupStaves.size() != 28 || etaMax - etaMin > 1e-5) {
            std::cout << "Gruppo geometrico non valido" << std::endl;
            return;
        }

        meanEta /= n;
        meanTotal /= n;
        meanPrimary /= n;
        meanDecay /= n;
        meanNonDecay /= n;
        meanInvalid /= n;

        double varTotal = 0.;
        double varPrimary = 0.;
        double varDecay = 0.;
        double varNonDecay = 0.;
        double varInvalid = 0.;

        for (const auto& c : chips) {
            varTotal += std::pow(c.total - meanTotal, 2);
            varPrimary += std::pow(c.primary - meanPrimary, 2);
            varDecay += std::pow(c.decay - meanDecay, 2);
            varNonDecay += std::pow(c.nonDecay - meanNonDecay, 2);
            varInvalid += std::pow(c.invalid - meanInvalid, 2);
        }

        double errTotal = std::sqrt(varTotal / (n - 1)) / std::sqrt(n);
        double errPrimary = std::sqrt(varPrimary / (n - 1)) / std::sqrt(n);
        double errDecay = std::sqrt(varDecay / (n - 1)) / std::sqrt(n);
        double errNonDecay = std::sqrt(varNonDecay / (n - 1)) / std::sqrt(n);
        double errInvalid = std::sqrt(varInvalid / (n - 1)) / std::sqrt(n);

        gTotal->SetPoint(point, meanEta, meanTotal);
        gTotal->SetPointError(point, 0., errTotal);

        gPrimary->SetPoint(point, meanEta, meanPrimary);
        gPrimary->SetPointError(point, 0., errPrimary);

        gDecay->SetPoint(point, meanEta, meanDecay);
        gDecay->SetPointError(point, 0., errDecay);

        gNonDecay->SetPoint(point, meanEta, meanNonDecay);
        gNonDecay->SetPointError(point, 0., errNonDecay);

        gInvalid->SetPoint(point, meanEta, meanInvalid);
        gInvalid->SetPointError(point, 0., errInvalid);

        point++;
    }

    if (staveIDs.size() != 28 || groups.size() != 84) {
        std::cout << "Errore nei gruppi geometrici" << std::endl;
        return;
    }

    gTotal->SetMarkerColor(kBlack);
    gTotal->SetLineColor(kBlack);
    gTotal->SetMarkerStyle(20);

    gPrimary->SetMarkerColor(kBlue);
    gPrimary->SetLineColor(kBlue);
    gPrimary->SetMarkerStyle(21);

    gDecay->SetMarkerColor(kRed);
    gDecay->SetLineColor(kRed);
    gDecay->SetMarkerStyle(22);

    gNonDecay->SetMarkerColor(kGreen + 2);
    gNonDecay->SetLineColor(kGreen + 2);
    gNonDecay->SetMarkerStyle(23);

    gInvalid->SetMarkerColor(kGray + 2);
    gInvalid->SetLineColor(kGray + 2);
    gInvalid->SetMarkerStyle(24);

    double yMax = 0.;

    for (auto* g : {gTotal, gPrimary, gDecay, gNonDecay, gInvalid}) {
        g->Sort();
        g->SetMarkerSize(0.9);

        for (int i = 0; i < g->GetN(); i++) {
            double eta, rate;
            g->GetPoint(i, eta, rate);
            yMax = std::max(yMax, rate + g->GetErrorY(i));
        }
    }

    // Grafico finale in eta con scala logaritmica
    TCanvas* c2 = new TCanvas(
        "c2", "Hit rate density vs eta", 1000, 750
    );

    c2->SetTicks(1, 1);
    c2->SetLeftMargin(0.15);
    c2->SetBottomMargin(0.12);
    c2->SetLogy();

    double yMinLog = 1e3;
    double yMaxLog = std::max(1.15 * yMax, 1e4);

    auto* frame = c2->DrawFrame(-2., yMinLog, 2., yMaxLog);
    frame->SetTitle(";#eta;Mean hit rate (Hz/cm^{2})");
    frame->GetYaxis()->SetTitleOffset(1.5);

    gTotal->Draw("P SAME");
    gPrimary->Draw("P SAME");
    gDecay->Draw("P SAME");
    gNonDecay->Draw("P SAME");

    TLegend* leg2 = new TLegend(0.53, 0.68, 0.88, 0.88);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);

    leg2->AddEntry(gTotal, "Total", "pe");
    leg2->AddEntry(gPrimary, "Primary", "pe");
    leg2->AddEntry(gDecay, "Decay secondaries", "pe");
    leg2->AddEntry(gNonDecay, "Non-decay secondaries", "pe");

    if (nInvalid > 0) {
        gInvalid->Draw("P SAME");
        leg2->AddEntry(gInvalid, "Unclassified", "pe");
    }

    leg2->Draw();

    c2->SaveAs("HitRateDecayVsEta_LogY.pdf");

    // Stampo i risultati
    std::cout << "\n===== PARAMETRI =====\n";
    std::cout << "Numero eventi: " << nEvents << std::endl;
    std::cout << "Numero chip: " << nChips << std::endl;
    std::cout << "Area chip: " << chipArea << " cm2" << std::endl;
    std::cout << "Numero stave: " << staveIDs.size() << std::endl;
    std::cout << "Numero gruppi: " << groups.size() << std::endl;
    std::cout << "Interaction rate: " << interactionRate << " Hz" << std::endl;
    std::cout << "Normalizzazione: " << normalization << std::endl;

    std::cout << "\n===== NUMERO DI HIT =====\n";
    std::cout << "Totali: " << nHitsTotal << std::endl;
    std::cout << "Primarie: " << nHitsPrimary << std::endl;
    std::cout << "Da decadimento: " << nHitsDecay << std::endl;
    std::cout << "Non da decadimento: " << nHitsNonDecay << std::endl;
    std::cout << "Non classificate: " << nInvalid << std::endl;

    std::cout << "\n===== HIT PER COLLISIONE =====\n";
    std::cout << "Totali: " << meanHitsTotal << std::endl;
    std::cout << "Primarie: " << meanHitsPrimary << std::endl;
    std::cout << "Da decadimento: " << meanHitsDecay << std::endl;
    std::cout << "Non da decadimento: " << meanHitsNonDecay << std::endl;

    std::cout << "\n===== RATE DENSITY MEDIO =====\n";
    std::cout << "Totale: "
              << hRateTotal->Integral() / (nChips * chipArea)
              << " Hz/cm2" << std::endl;
    std::cout << "Primari: "
              << hRatePrimary->Integral() / (nChips * chipArea)
              << " Hz/cm2" << std::endl;
    std::cout << "Decadimenti: "
              << hRateDecay->Integral() / (nChips * chipArea)
              << " Hz/cm2" << std::endl;
    std::cout << "Non decadimenti: "
              << hRateNonDecay->Integral() / (nChips * chipArea)
              << " Hz/cm2" << std::endl;

    // Salvo i risultati
    TFile* outFile = TFile::Open(
        "HitRateDecayITOF.root", "RECREATE"
    );

    if (!outFile || outFile->IsZombie()) {
        std::cout << "Errore apertura file output" << std::endl;
        return;
    }

    outFile->cd();

    hHitsTotal->Write();
    hHitsPrimary->Write();
    hHitsDecay->Write();
    hHitsNonDecay->Write();
    hHitsInvalid->Write();

    hRateTotal->Write();
    hRatePrimary->Write();
    hRateDecay->Write();
    hRateNonDecay->Write();
    hRateInvalid->Write();

    gTotal->Write();
    gPrimary->Write();
    gDecay->Write();
    gNonDecay->Write();
    gInvalid->Write();

    c1->Write();
    c2->Write();

    outFile->Close();
    hitFile->Close();
    kineFile->Close();

    std::cout << "\nAnalisi terminata" << std::endl;
}