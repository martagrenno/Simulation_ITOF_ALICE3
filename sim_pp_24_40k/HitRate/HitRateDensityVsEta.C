#include <TFile.h>
#include <TH1D.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TProfile.h>
#include <TCanvas.h>
#include <TGeoManager.h>
#include <TStyle.h>

#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "MathUtils/Utils.h"
#include "MathUtils/Cartesian.h"

#include <iostream>
#include <cmath>
#include <map>
#include <tuple>
#include <vector>

void HitRateDensityVsEta()
{
    // Carico la geometria
    if (!TGeoManager::Import("../o2sim_geometry.root"))
        return;

    auto* geom = o2::iotof::GeometryTGeo::Instance();

    if (!geom) return;

    geom->fillMatrixCache(
        o2::math_utils::bit2Mask(
            o2::math_utils::TransformType::L2G
        )
    );

    int nChips = geom->getITOFNumberOfChips();
    int firstChip = geom->getIOTOFFirstChipIndex(0);

    // Calcolo l'area attiva del chip
    const auto& specs =
        o2::iotof::ChipSpecificsParam::Instance();

    double chipArea =
        specs.ActiveMatrixSizeRows() *
        specs.ActiveMatrixSizeCols();

    if (chipArea <= 0.) return;

    std::cout << "Area chip: " << chipArea
              << " cm2" << std::endl;

    // Apro il file degli hit rate
    TFile* file = TFile::Open("HitRatePerChipITOF.root");

    if (!file || file->IsZombie()) return;

    TH1D* hHitRate = nullptr;
    file->GetObject("hHitRatePerChip", hHitRate);

    if (!hHitRate || hHitRate->GetNbinsX() != nChips) {
        file->Close();
        return;
    }

    // Grafico con tutti i chip
    TGraph* gHitDensityEta = new TGraph();

    gHitDensityEta->SetName("gHitDensityEta");
    gHitDensityEta->SetTitle(
        ";#eta;Hit rate (Hz/cm^{2})"
    );

    // Media per intervalli di eta
    TProfile* pHitDensityEta = new TProfile(
        "pHitDensityEta",
        ";#eta;Mean hit rate (Hz/cm^{2})",
        100, -3., 3.
    );

    pHitDensityEta->SetDirectory(nullptr);

    // Grafico della media sulle stave
    TGraphErrors* gMeanHitDensityEta = new TGraphErrors();

    gMeanHitDensityEta->SetName("gMeanHitDensityEta");
    gMeanHitDensityEta->SetTitle(
        ";#eta;Mean hit rate (Hz/cm^{2})"
    );

    // Raggruppo i chip equivalenti delle diverse stave
    struct ChipData {
        double eta;
        double density;
    };

    using GroupKey = std::tuple<int, int, int, int>;

    std::map<GroupKey, std::vector<ChipData>> groups;

    // Origine locale del chip
    const o2::math_utils::Point3D<float>
        local(0.f, 0.f, 0.f);

    // Loop sui chip ITOF
    for (int i = 0; i < nChips; i++) {

        int chipID = firstChip + i;

        // Passo alle coordinate globali
        auto global = geom->getMatrixL2G(chipID) * local;

        double x = global.X();
        double y = global.Y();
        double z = global.Z();

        // Calcolo eta
        double r = std::sqrt(x*x + y*y);

        if (r <= 0.) {
            std::cerr << "Raggio non valido" << std::endl;
            file->Close();
            return;
        }

        double eta = std::asinh(z/r);

        // Leggo l'hit rate del chip e divido per l'area
        double rate = hHitRate->GetBinContent(i + 1);
        double density = rate / chipArea;

        gHitDensityEta->SetPoint(i, eta, density);

        pHitDensityEta->Fill(eta, density);

        // Ricavo la posizione del chip nella stave
        int layer, stave, substave, module, chip;

        if (!geom->getIOTOFChipId(
                chipID, layer, stave,
                substave, module, chip)) {

            std::cerr << "Errore chip ID" << std::endl;
            file->Close();
            return;
        }

        // Non includo la stave per poter fare la media
        GroupKey key =
            std::make_tuple(layer, substave, module, chip);

        groups[key].push_back({eta, density});
    }

    // Calcolo la media sulle stave
    int point = 0;

    for (const auto& entry : groups) {

        const auto& data = entry.second;

        int n = data.size();

        if (n != 28) {
            std::cerr << "Gruppo incompleto" << std::endl;
            file->Close();
            return;
        }

        double sumEta = 0.;
        double sumDensity = 0.;

        for (const auto& c : data) {
            sumEta += c.eta;
            sumDensity += c.density;
        }

        double meanEta = sumEta / n;
        double meanDensity = sumDensity / n;

        // Calcolo la deviazione standard
        double sumDiff = 0.;

        for (const auto& c : data) {
            double diff = c.density - meanDensity;
            sumDiff += diff * diff;
        }

        double sigma = std::sqrt(sumDiff / (n - 1));
        double error = sigma / std::sqrt(double(n));

        gMeanHitDensityEta->SetPoint(
            point, meanEta, meanDensity
        );

        gMeanHitDensityEta->SetPointError(
            point, 0., error
        );

        point++;
    }

    gMeanHitDensityEta->Sort();

    std::cout << "Numero chip: " << nChips << std::endl;
    std::cout << "Numero punti medi: " << point << std::endl;

    // Impostazioni grafiche
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Grafico con tutti i chip
    TCanvas* c1 = new TCanvas("c1", "", 1000, 700);

    c1->SetGrid();

    gHitDensityEta->SetMarkerStyle(20);
    gHitDensityEta->SetMarkerSize(0.5);
    gHitDensityEta->SetMarkerColor(kBlue + 1);
    gHitDensityEta->SetMinimum(0.);

    gHitDensityEta->Draw("AP");

    c1->SaveAs("HitRateDensityVsEta.pdf");

    // Grafico della media per bin di eta
    TCanvas* c2 = new TCanvas("c2", "", 1000, 700);

    c2->SetGrid();

    pHitDensityEta->SetMarkerStyle(20);
    pHitDensityEta->SetMarkerColor(kRed + 1);
    pHitDensityEta->SetLineColor(kRed + 1);
    pHitDensityEta->SetMinimum(0.);

    pHitDensityEta->Draw("E1");

    c2->SaveAs("ProfileHitRateDensityVsEta.pdf");

    // Grafico della media sulle stave
    TCanvas* c3 = new TCanvas("c3", "", 1000, 700);

    c3->SetGrid();

    gMeanHitDensityEta->SetMarkerStyle(20);
    gMeanHitDensityEta->SetMarkerColor(kBlue + 1);
    gMeanHitDensityEta->SetLineColor(kBlue + 1);
    gMeanHitDensityEta->SetMinimum(0.);

    gMeanHitDensityEta->Draw("AP");

    c3->SaveAs("MeanHitRateDensityVsEta.pdf");

    // Salvo i grafici
    TFile output("HitRateDensityVsEta.root", "RECREATE");

    gHitDensityEta->Write();
    pHitDensityEta->Write();
    gMeanHitDensityEta->Write();

    output.Close();
    file->Close();
}