
#include <TFile.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TProfile.h>
#include <TGeoManager.h>
#include <TStyle.h>

#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "MathUtils/Utils.h"
#include "MathUtils/Cartesian.h"

#include <iostream>
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>
#include <map>
#include <tuple>
#include <set>

void DigitRateDensityVsEta()
{
    // ==========================================
    // 1. Caricamento della geometria
    // ==========================================

    if (!TGeoManager::Import("../o2sim_geometry.root")) {
        std::cerr << "Errore caricamento geometria!"
                  << std::endl;
        return;
    }

    auto* geom = o2::iotof::GeometryTGeo::Instance();

    if (!geom) {
        std::cerr << "Geometria non disponibile!"
                  << std::endl;
        return;
    }

    geom->fillMatrixCache(
        o2::math_utils::bit2Mask(
            o2::math_utils::TransformType::L2G
        )
    );

    const int nChipsITOF =
        geom->getITOFNumberOfChips();

    const int firstChip =
        geom->getIOTOFFirstChipIndex(0);

    const int lastChip =
        firstChip + nChipsITOF - 1;

    // ==========================================
    // 2. Calcolo dell'area attiva del chip
    // ==========================================

    const auto& specs =
        o2::iotof::ChipSpecificsParam::Instance();

    const double sizeX =
        specs.ActiveMatrixSizeRows();

    const double sizeZ =
        specs.ActiveMatrixSizeCols();

    const double chipArea = sizeX * sizeZ;

    if (!std::isfinite(chipArea) ||
        sizeX <= 0. || sizeZ <= 0.) {

        std::cerr << "Area del chip non valida!"
                  << std::endl;
        return;
    }

    std::cout << "\n===== AREA DEL CHIP =====\n";

    std::cout << "Numero righe: "
              << specs.NRows << "\n";

    std::cout << "Numero colonne: "
              << specs.NCols << "\n";

    std::cout << "Dimensione attiva X: "
              << sizeX << " cm\n";

    std::cout << "Dimensione attiva Z: "
              << sizeZ << " cm\n";

    std::cout << "Area attiva: "
              << chipArea << " cm2\n";

    std::cout << "=========================\n";

    // ==========================================
    // 3. Apertura del file dei rate
    // ==========================================

    TFile* file =
        TFile::Open("DigitRatePerChipITOF.root");

    if (!file || file->IsZombie()) {

        std::cerr << "Errore apertura file!"
                  << std::endl;
        return;
    }

    TH1D* hRatePerChip = nullptr;

    file->GetObject(
        "hRatePerChip", hRatePerChip
    );

    if (!hRatePerChip) {

        std::cerr << "Istogramma non trovato!"
                  << std::endl;

        file->Close();
        return;
    }

    if (hRatePerChip->GetNbinsX() != nChipsITOF) {

        std::cerr << "Numero di bin incompatibile "
                  << "con la geometria!"
                  << std::endl;

        file->Close();
        return;
    }

    // ==========================================
    // 4. Creazione dei grafici
    // ==========================================

    const int nBinsEta = 100;
    const double etaMin = -3.;
    const double etaMax = 3.;

    // Rate originale in Hz/chip

    TGraph* gRateEta = new TGraph();

    gRateEta->SetName("gRateEta");

    gRateEta->SetTitle(
        "ITOF - Digit rate per chip;"
        "#eta;Digit rate (Hz/chip)"
    );

    // Rate normalizzato per area

    TGraph* gDensityEta = new TGraph();

    gDensityEta->SetName("gDensityEta");

    gDensityEta->SetTitle(
        "ITOF - Digit rate density;"
        "#eta;Digit rate (Hz/cm^{2})"
    );

    // Profilo medio per bin di eta

    TProfile* pDensityEta = new TProfile(
        "pDensityEta",
        "ITOF - Mean digit rate density;"
        "#eta;Mean digit rate (Hz/cm^{2})",
        nBinsEta, etaMin, etaMax
    );

    // Numero di chip per bin di eta

    TH1D* hChipsEta = new TH1D(
        "hChipsEta",
        "ITOF - Chips vs eta;"
        "#eta;Number of chips",
        nBinsEta, etaMin, etaMax
    );

    pDensityEta->SetDirectory(nullptr);
    hChipsEta->SetDirectory(nullptr);

    // Media sulle stave con errore sulla media

    TGraphErrors* gMeanDensityEta =
        new TGraphErrors();

    gMeanDensityEta->SetName(
        "gMeanDensityEta"
    );

    gMeanDensityEta->SetTitle(
        "ITOF - Azimuthally averaged digit rate;"
        "#eta;Mean digit rate (Hz/cm^{2})"
    );

    // Media sulle stave con deviazione standard

    TGraphErrors* gSpreadDensityEta =
        new TGraphErrors();

    gSpreadDensityEta->SetName(
        "gSpreadDensityEta"
    );

    gSpreadDensityEta->SetTitle(
        "ITOF - Digit rate spread across staves;"
        "#eta;Mean digit rate (Hz/cm^{2})"
    );

    // ==========================================
    // 5. Struttura per la media sulle stave
    // ==========================================

    struct ChipData {

        double eta;
        double density;
        int stave;
    };

    // Raggruppamento dei chip per:
    // layer, substave, modulo, chip nel modulo

    using GroupKey =
        std::tuple<int, int, int, int>;

    std::map<GroupKey,
             std::vector<ChipData>> groups;

    std::set<int> staveIDs;

    // ==========================================
    // 6. Loop sui chip ITOF
    // ==========================================

    int point = 0;

    double minEta =
        std::numeric_limits<double>::infinity();

    double maxEta =
        -std::numeric_limits<double>::infinity();

    double totalRate = 0.;

    // Origine del sistema locale del sensore

    const o2::math_utils::Point3D<float>
        local(0.f, 0.f, 0.f);

    for (int chipID = firstChip;
         chipID <= lastChip;
         ++chipID) {

        // Coordinate globali del chip

        const auto& matrix =
            geom->getMatrixL2G(chipID);

        const auto global = matrix * local;

        const double x = global.X();
        const double y = global.Y();
        const double z = global.Z();

        // Distanza radiale

        const double r = std::hypot(x, y);

        if (!std::isfinite(r) || r <= 0.)
            continue;

        // Pseudorapidita' geometrica

        const double eta =
            std::asinh(z / r);

        if (!std::isfinite(eta))
            continue;

        // Recupero del bin associato al chip

        const int bin =
            chipID - firstChip + 1;

        // Controllo associazione Chip ID - bin

        if (std::abs(
                hRatePerChip->GetBinCenter(bin)
                - chipID) > 1.e-6) {

            std::cerr << "Errore Chip ID - bin!"
                      << std::endl;

            file->Close();
            return;
        }

        // Rate originale in Hz/chip

        const double rate =
            hRatePerChip->GetBinContent(bin);

        if (!std::isfinite(rate) || rate < 0.) {

            std::cerr << "Rate non valido per chip "
                      << chipID << std::endl;

            file->Close();
            return;
        }

        // Normalizzazione per area attiva
        // Da Hz/chip a Hz/cm2

        const double rateDensity =
            rate / chipArea;

        totalRate += rate;

        // Recupero degli indici geometrici

        int layer;
        int stave;
        int substave;
        int module;
        int chip;

        if (!geom->getIOTOFChipId(
                chipID,
                layer,
                stave,
                substave,
                module,
                chip)) {

            std::cerr << "Errore indici geometrici "
                      << chipID << std::endl;

            file->Close();
            return;
        }

        staveIDs.insert(stave);

        // Raggruppamento dei chip equivalenti
        // appartenenti a stave differenti

        GroupKey key =
            std::make_tuple(
                layer, substave, module, chip
            );

        groups[key].push_back({
            eta,
            rateDensity,
            stave
        });

        // Riempimento dei grafici

        gRateEta->SetPoint(
            point, eta, rate
        );

        gDensityEta->SetPoint(
            point, eta, rateDensity
        );

        pDensityEta->Fill(
            eta, rateDensity
        );

        hChipsEta->Fill(eta);

        ++point;

        minEta = std::min(minEta, eta);
        maxEta = std::max(maxEta, eta);

        // Stampa dei primi 10 chip

        if (chipID < firstChip + 10) {

            std::cout
                << "Chip: " << chipID
                << " | Stave: " << stave
                << " | Modulo: " << module
                << " | Chip nel modulo: " << chip
                << " | Eta: " << eta
                << " | Rate: " << rate
                << " Hz"
                << " | Density: " << rateDensity
                << " Hz/cm2"
                << std::endl;
        }
    }

    // ==========================================
    // 7. Controllo dei chip analizzati
    // ==========================================

    std::cout << "\n===== RISULTATI =====\n";

    std::cout << "Chip ITOF: "
              << nChipsITOF << "\n";

    std::cout << "Chip analizzati: "
              << point << "\n";

    std::cout << "Numero stave: "
              << staveIDs.size() << "\n";

    std::cout << "Eta minima: "
              << minEta << "\n";

    std::cout << "Eta massima: "
              << maxEta << "\n";

    std::cout << "Rate totale originale: "
              << hRatePerChip->Integral()
              << " Hz\n";

    std::cout << "Rate totale analizzato: "
              << totalRate << " Hz\n";

    if (point != nChipsITOF ||
        std::abs(maxEta - minEta) < 1.e-6) {

        std::cerr << "Errore geometrico!"
                  << std::endl;

        file->Close();
        return;
    }

    if (staveIDs.size() != 28 ||
        groups.size() != 84) {

        std::cerr << "Struttura geometrica diversa "
                  << "da quella attesa!"
                  << std::endl;

        file->Close();
        return;
    }

    // ==========================================
    // 8. Media sulle 28 stave
    // ==========================================

    int meanPoint = 0;

    double maxEtaSpread = 0.;

    // Tolleranza numerica sulla stessa eta

    const double etaTolerance = 1.e-5;

    double sumMeanDensity = 0.;

    for (const auto& entry : groups) {

        const auto& data = entry.second;

        const int n = data.size();

        std::set<int> groupStaves;

        for (const auto& c : data) {
            groupStaves.insert(c.stave);
        }

        // Ogni gruppo deve contenere
        // un chip per ciascuna stave

        if (n != 28 ||
            groupStaves != staveIDs) {

            std::cerr << "Gruppo incompleto!"
                      << std::endl;

            file->Close();
            return;
        }

        double sumEta = 0.;
        double sumDensity = 0.;

        double groupMinEta =
            std::numeric_limits<double>::infinity();

        double groupMaxEta =
            -std::numeric_limits<double>::infinity();

        for (const auto& c : data) {

            sumEta += c.eta;
            sumDensity += c.density;

            groupMinEta =
                std::min(groupMinEta, c.eta);

            groupMaxEta =
                std::max(groupMaxEta, c.eta);
        }

        // Media della pseudorapidita'

        const double meanEta = sumEta / n;

        // Media del digit rate normalizzato

        const double meanDensity =
            sumDensity / n;

        // Controllo equivalenza geometrica

        const double etaSpread =
            groupMaxEta - groupMinEta;

        maxEtaSpread =
            std::max(maxEtaSpread, etaSpread);

        if (etaSpread > etaTolerance) {

            std::cerr << "Attenzione: chip del gruppo "
                      << "con eta differenti!"
                      << std::endl;

            std::cerr << "Delta eta: "
                      << etaSpread << std::endl;

            file->Close();
            return;
        }

        // ======================================
        // 9. Deviazione standard ed errore medio
        // ======================================

        double sumSquaredDiff = 0.;

        for (const auto& c : data) {

            const double diff =
                c.density - meanDensity;

            sumSquaredDiff += diff * diff;
        }

        // Deviazione standard campionaria

        const double sigma =
            std::sqrt(
                sumSquaredDiff / (n - 1)
            );

        // Errore standard sulla media

        const double errorMean =
            sigma / std::sqrt(double(n));

        // Grafico con errore standard

        gMeanDensityEta->SetPoint(
            meanPoint,
            meanEta,
            meanDensity
        );

        gMeanDensityEta->SetPointError(
            meanPoint,
            0.,
            errorMean
        );

        // Grafico con deviazione standard

        gSpreadDensityEta->SetPoint(
            meanPoint,
            meanEta,
            meanDensity
        );

        gSpreadDensityEta->SetPointError(
            meanPoint,
            0.,
            sigma
        );

        sumMeanDensity += meanDensity;

        ++meanPoint;
    }

    // Ordinamento per eta crescente

    gMeanDensityEta->Sort();
    gSpreadDensityEta->Sort();

    // ==========================================
    // 10. Controlli finali
    // ==========================================

    const double meanDensityAll =
        totalRate / (nChipsITOF * chipArea);

    const double meanDensityGroups =
        sumMeanDensity / meanPoint;

    std::cout << "\n===== MEDIA SULLE STAVE =====\n";

    std::cout << "Numero punti medi: "
              << meanPoint << "\n";

    std::cout << "Chip per punto medio: 28\n";

    std::cout << "Massimo Delta eta nei gruppi: "
              << maxEtaSpread << "\n";

    std::cout << "Rate density media globale: "
              << meanDensityAll
              << " Hz/cm2\n";

    std::cout << "Media degli 84 punti: "
              << meanDensityGroups
              << " Hz/cm2\n";

    std::cout << "Differenza: "
              << meanDensityGroups
                 - meanDensityAll
              << " Hz/cm2\n";

    std::cout << "=============================\n";

    // ==========================================
    // 11. Impostazioni grafiche
    // ==========================================

    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    // Rate originale

    gRateEta->SetMarkerStyle(20);
    gRateEta->SetMarkerSize(0.5);
    gRateEta->SetMarkerColor(kBlue + 1);
    gRateEta->SetMinimum(0.);

    // Rate normalizzato

    gDensityEta->SetMarkerStyle(20);
    gDensityEta->SetMarkerSize(0.5);
    gDensityEta->SetMarkerColor(kBlue + 1);
    gDensityEta->SetMinimum(0.);

    // Profilo medio

    pDensityEta->SetMarkerStyle(20);
    pDensityEta->SetMarkerColor(kRed + 1);
    pDensityEta->SetLineColor(kRed + 1);
    pDensityEta->SetMinimum(0.);

    // Media sulle stave

    gMeanDensityEta->SetMarkerStyle(20);
    gMeanDensityEta->SetMarkerSize(0.9);
    gMeanDensityEta->SetMarkerColor(kBlue + 1);
    gMeanDensityEta->SetLineColor(kBlue + 1);
    gMeanDensityEta->SetMinimum(0.);

    // Deviazione standard

    gSpreadDensityEta->SetMarkerStyle(20);
    gSpreadDensityEta->SetMarkerSize(0.9);
    gSpreadDensityEta->SetMarkerColor(kRed + 1);
    gSpreadDensityEta->SetLineColor(kRed + 1);
    gSpreadDensityEta->SetMinimum(0.);

    // ==========================================
    // 12. Grafico con tutti i chip
    // ==========================================


    


    TCanvas* c1 = new TCanvas(
        "cDensityEta",
        "Digit rate density",
        1000, 700
    );

    c1->SetGrid();

    gDensityEta->Draw("AP");

    c1->SaveAs(
        "DigitRateDensityVsEta.pdf"
    );

    // ==========================================
    // 13. Profilo medio per bin di eta
    // ==========================================

    TCanvas* c2 = new TCanvas(
        "cProfileDensity",
        "Mean rate density per eta bin",
        1000, 700
    );

    c2->SetGrid();

    pDensityEta->Draw("E1");

    c2->SaveAs(
        "ProfileDigitRateDensityVsEta.pdf"
    );

    // ==========================================
    // 14. Media sulle stave
    // ==========================================

    TCanvas* c3 = new TCanvas(
        "cMeanDensity",
        "Azimuthally averaged rate density",
        1000, 700
    );

    c3->SetGrid();

    gMeanDensityEta->Draw("AP");

    c3->SaveAs(
        "MeanDigitRateDensityVsEta.pdf"
    );

    // ==========================================
    // 15. Dispersione tra le stave
    // ==========================================

    TCanvas* c4 = new TCanvas(
        "cSpreadDensity",
        "Rate density spread across staves",
        1000, 700
    );

    c4->SetGrid();

    gSpreadDensityEta->Draw("AP");

    c4->SaveAs(
        "SpreadDigitRateDensityVsEta.pdf"
    );

    // ==========================================
    // 16. Distribuzione dei chip
    // ==========================================

    TCanvas* c5 = new TCanvas(
        "cChipsEta",
        "Chips vs eta",
        1000, 700
    );

    c5->SetGrid();

    hChipsEta->SetLineColor(kBlue + 1);
    hChipsEta->SetFillColor(kBlue - 9);

    hChipsEta->Draw("HIST");

    c5->SaveAs(
        "ChipsVsEta_Density.pdf"
    );

    // ==========================================
    // 17. Grafico originale
    // ==========================================

    TCanvas* c6 = new TCanvas(
        "cOriginalRate",
        "Original digit rate",
        1000, 700
    );

    c6->SetGrid();

    gRateEta->Draw("AP");

    c6->SaveAs(
        "DigitRatePerChipVsEta_Original.pdf"
    );

    // ==========================================
    // 18. Salvataggio dei risultati
    // ==========================================

    TFile output(
        "DigitRateDensityVsEta.root",
        "RECREATE"
    );

    if (output.IsZombie()) {

        std::cerr << "Errore creazione output!"
                  << std::endl;

        file->Close();
        return;
    }

    gRateEta->Write();
    gDensityEta->Write();
    pDensityEta->Write();
    hChipsEta->Write();

    gMeanDensityEta->Write();
    gSpreadDensityEta->Write();

    output.Close();
    file->Close();

    std::cout << "\nAnalisi completata!"
              << std::endl;
}
