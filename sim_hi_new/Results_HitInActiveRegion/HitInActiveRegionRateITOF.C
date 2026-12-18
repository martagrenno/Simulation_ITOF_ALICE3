#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TGeoManager.h>
#include "DataFormatsIOTOF/Digit.h"
#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "SimulationDataFormat/DigitizationContext.h"
#include "MathUtils/Utils.h"
#include "MathUtils/Cartesian.h"
#include <iostream>
#include <vector>
#include <map>
#include <tuple>
#include <set>
#include <cmath>
#include <algorithm>

void HitInActiveRegionRateITOF()
{
    // 1. Parametri e geometria
    const double interactionRate = 100000.; // Pb-Pb, Hz
    if (!TGeoManager::Import("../o2sim_geometry.root")) {
        std::cerr << "Errore caricamento geometria\n";
        return;
    }
    auto* geom = o2::iotof::GeometryTGeo::Instance();
    geom->fillMatrixCache(o2::math_utils::bit2Mask(
        o2::math_utils::TransformType::L2G));
    const int nChips = geom->getITOFNumberOfChips();
    const int firstChip = geom->getIOTOFFirstChipIndex(0);
    const int lastChip = firstChip + nChips - 1;
    const auto& specs = o2::iotof::ChipSpecificsParam::Instance();
    const double chipArea = specs.ActiveMatrixSizeRows() *
                            specs.ActiveMatrixSizeCols();
    if (nChips <= 0 || !std::isfinite(chipArea) || chipArea <= 0.) return;

    // 2. Numero di collisioni dalla digitizzazione
    auto* context = o2::steer::DigitizationContext::loadFromFile(
        "collisioncontext.root");
    if (!context) { std::cerr << "Context non trovato\n"; return; }
    const long long nCollisions = context->getEventRecords().size();
    if (nCollisions <= 0) return;
    const double normalization = interactionRate / nCollisions;
    std::cout << "Collisioni: " << nCollisions << "\nChip ITOF: " << nChips
              << "\nArea attiva chip: " << chipArea << " cm2\n"
              << "Fattore di normalizzazione: " << normalization << '\n';
    if (nCollisions != 400) std::cout << "ATTENZIONE: attese 400 collisioni\n";

    // 3. Apro il file dei digit della configurazione Hit in active region
    TFile* file = TFile::Open("tf3digits.root");
    if (!file || file->IsZombie()) { std::cerr << "File non valido\n"; return; }
    TTree* tree = nullptr;
    file->GetObject("o2sim", tree);
    if (!tree || tree->GetEntries() <= 0) { file->Close(); return; }
    std::vector<o2::iotof::Digit>* digits = nullptr;
    if (tree->SetBranchAddress("TF3Digit", &digits) < 0) { file->Close(); return; }

    // 4. Conteggio per chip (stesso nome ROOT delle macro precedenti)
    TH1D* hDigitsPerChip = new TH1D("hDigitsPerChip",
        ";Chip ID;Number of hits in active region", nChips,
        firstChip - 0.5, lastChip + 0.5);
    hDigitsPerChip->SetDirectory(nullptr);
    hDigitsPerChip->Sumw2();
    long long totalTF3 = 0;
    long long totalITOF = 0;
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
        if (tree->GetEntry(i) <= 0 || !digits) {
            std::cerr << "Errore lettura entry " << i << '\n'; file->Close(); return;
        }
        for (const auto& digit : *digits) {
            ++totalTF3;
            int chipID = digit.getChipIndex();
            if (chipID < firstChip || chipID > lastChip) continue;
            hDigitsPerChip->Fill(chipID);
            ++totalITOF;
        }
    }
    file->Close();
    if (hDigitsPerChip->Integral() != totalITOF) return;

    // 5. Rate in Hz e densita di rate in Hz/cm2
    TH1D* hRatePerChip = (TH1D*)hDigitsPerChip->Clone("hRatePerChip");
    hRatePerChip->SetDirectory(nullptr);
    hRatePerChip->SetTitle(";Chip ID;Rate (Hz)");
    hRatePerChip->Scale(normalization);
    TH1D* hDensityPerChip = (TH1D*)hRatePerChip->Clone("hDensityPerChip");
    hDensityPerChip->SetDirectory(nullptr);
    hDensityPerChip->SetTitle(";Chip ID;Rate density (Hz/cm^{2})");
    hDensityPerChip->Scale(1. / chipArea);

    // 6. Grafici in eta geometrica
    TGraph* gRateEta = new TGraph();
    gRateEta->SetName("gRateEta");
    gRateEta->SetTitle(";#eta_{chip};Rate (Hz/chip)");
    TGraph* gDensityEta = new TGraph();
    gDensityEta->SetName("gDensityEta");
    gDensityEta->SetTitle(";#eta_{chip};Rate density (Hz/cm^{2})");
    TGraphErrors* gMeanDensityEta = new TGraphErrors();
    gMeanDensityEta->SetName("gMeanDensityEta");
    gMeanDensityEta->SetTitle(";#eta_{chip};Mean rate density (Hz/cm^{2})");

    // Stesso raggruppamento geometrico della vecchia macro:
    // un chip equivalente per ciascuna stave.
    struct ChipData { double eta; double density; int stave; };
    std::map<std::tuple<int,int,int,int>, std::vector<ChipData>> groups;
    const o2::math_utils::Point3D<float> local(0.f, 0.f, 0.f);
    for (int chipID = firstChip; chipID <= lastChip; ++chipID) {
        const auto global = geom->getMatrixL2G(chipID) * local;
        const double r = std::hypot(global.X(), global.Y());
        if (!std::isfinite(r) || r <= 0.) return;
        const double eta = std::asinh(global.Z() / r);
        if (!std::isfinite(eta)) return;
        const int bin = chipID - firstChip + 1;
        const double rate = hRatePerChip->GetBinContent(bin);
        const double density = hDensityPerChip->GetBinContent(bin);
        gRateEta->SetPoint(bin-1, eta, rate);
        gDensityEta->SetPoint(bin-1, eta, density);
        int layer, stave, substave, module, chip;
        if (!geom->getIOTOFChipId(chipID, layer, stave, substave, module, chip)) {
            std::cerr << "Errore indici geometrici\n"; return;
        }
        groups[std::make_tuple(layer, substave, module, chip)].push_back({eta,density,stave});
    }

    // 7. Media sulle stave e errore standard della media
    if (groups.size() != 84) { std::cerr << "Attesi 84 gruppi\n"; return; }
    int point = 0;
    for (const auto& entry : groups) {
        const auto& chips = entry.second;
        const int n = chips.size();
        double meanEta = 0., meanDensity = 0.;
        double minEta = chips.front().eta, maxEta = minEta;
        std::set<int> staves;
        for (const auto& c : chips) {
            meanEta += c.eta;
            meanDensity += c.density;
            staves.insert(c.stave);
            minEta = std::min(minEta,c.eta);
            maxEta = std::max(maxEta,c.eta);
        }
        if (n != 28 || staves.size() != 28 || maxEta-minEta > 1.e-5) {
            std::cerr << "Gruppo geometrico non valido\n"; return;
        }
        meanEta /= n;
        meanDensity /= n;
        double sumSquaredDiff = 0.;
        for (const auto& c : chips) {
            double diff = c.density - meanDensity;
            sumSquaredDiff += diff * diff;
        }
        double sigma = std::sqrt(sumSquaredDiff / (n-1));
        double errorMean = sigma / std::sqrt(double(n));
        gMeanDensityEta->SetPoint(point, meanEta, meanDensity);
        gMeanDensityEta->SetPointError(point, 0., errorMean);
        ++point;
    }
    gMeanDensityEta->Sort();

    // 8. Risultati numerici
    std::cout << "\n===== RISULTATI =====\n"
              << "Hit in active region TF3: " << totalTF3 << '\n'
              << "Hit in active region ITOF: " << totalITOF << '\n'
              << "Integrale conteggi: " << hDigitsPerChip->Integral() << '\n'
              << "Media per collisione ITOF: " << double(totalITOF)/nCollisions << '\n'
              << "Media per chip per collisione: " << double(totalITOF)/nCollisions/nChips << '\n'
              << "Rate totale ITOF: " << hRatePerChip->Integral() << " Hz\n"
              << "Rate medio per chip: " << hRatePerChip->Integral()/nChips << " Hz\n"
              << "Densita media globale: " << hDensityPerChip->Integral()/nChips << " Hz/cm2\n"
              << "Punti medi in eta: " << point << '\n';

    // 9. Grafici essenziali
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    hDigitsPerChip->SetLineColor(kRed+1);
    hDigitsPerChip->SetFillColor(kRed-9);
    hDigitsPerChip->SetMinimum(0.);
    hRatePerChip->SetLineColor(kRed+1);
    hRatePerChip->SetFillColor(kRed-9);
    hRatePerChip->SetMinimum(0.);
    hDensityPerChip->SetLineColor(kRed+1);
    hDensityPerChip->SetFillColor(kRed-9);
    hDensityPerChip->SetMinimum(0.);
    gDensityEta->SetMarkerColor(kRed+1);
    gDensityEta->SetMarkerStyle(20);
    gDensityEta->SetMarkerSize(.5);
    gDensityEta->SetMinimum(0.);
    gMeanDensityEta->SetMarkerColor(kRed+1);
    gMeanDensityEta->SetLineColor(kRed+1);
    gMeanDensityEta->SetMarkerStyle(20);
    gMeanDensityEta->SetMarkerSize(.9);
    gMeanDensityEta->SetMinimum(0.);

    TCanvas* c1 = new TCanvas("cCounts","Counts per chip",1200,600);
    hDigitsPerChip->Draw("HIST");
    c1->SaveAs("HitInActiveRegionPerChipITOF.pdf");
    TCanvas* c2 = new TCanvas("cRate","Rate per chip",1200,600);
    hRatePerChip->Draw("HIST");
    c2->SaveAs("HitInActiveRegionRatePerChipITOF.pdf");
    TCanvas* c3 = new TCanvas("cDensity","Density per chip",1200,600);
    hDensityPerChip->Draw("HIST");
    c3->SaveAs("HitInActiveRegionDensityPerChipITOF.pdf");
    TCanvas* c4 = new TCanvas("cEta","Density vs eta",1000,700);
    gDensityEta->Draw("AP");
    c4->SaveAs("HitInActiveRegionRateDensityVsEta.pdf");
    TCanvas* c5 = new TCanvas("cMeanEta","Mean density vs eta",1000,700);
    gMeanDensityEta->Draw("AP");
    c5->SaveAs("MeanHitInActiveRegionRateDensityVsEta.pdf");

    // 10. Salvo tutto in un solo file ROOT
    TFile output("HitInActiveRegionRateITOF.root", "RECREATE");
    if (output.IsZombie()) { std::cerr << "Errore output ROOT\n"; return; }
    hDigitsPerChip->Write();
    hRatePerChip->Write();
    hDensityPerChip->Write();
    gRateEta->Write();
    gDensityEta->Write();
    gMeanDensityEta->Write();
    output.Close();
    std::cout << "Analisi terminata\n";
}
