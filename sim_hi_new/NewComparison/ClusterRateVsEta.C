#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TGeoManager.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TH1D.h>
#include <TStyle.h>

#include "DataFormatsIOTOF/Cluster.h"
#include "DataFormatsIOTOF/Digit.h"
#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "SimulationDataFormat/DigitizationContext.h"
#include "MathUtils/Utils.h"
#include "MathUtils/Cartesian.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>

void ClusterRateVsEta(double interactionRate = 100000.,
                     const char* clusterFile = "tf3clusters.root")
{
    // Configurazioni Pb-Pb
    const int nConfigs = 4;
    const char* folders[nConfigs] = {
        "../Results_mask_standard",
        "../Results_mask_0",
        "../Results_TDCBusy0",
        "../Results_StandardSteps"
    };
    const char* names[nConfigs] = {
        "Standard", "Mask0", "TDCBusy0", "StandardSteps"
    };
    const char* labels[nConfigs] = {
        "Standard", "Masking window = 0",
        "TDC busy time = 0", "Standard steps, others = 0"
    };
    const int colors[nConfigs] = {kBlue+1, kOrange+7, kMagenta+2, kRed+1};

    // Geometria e area attiva
    if (!TGeoManager::Import("../o2sim_geometry.root")) return;
    auto* geom = o2::iotof::GeometryTGeo::Instance();
    geom->fillMatrixCache(o2::math_utils::bit2Mask(
        o2::math_utils::TransformType::L2G));

    const int nChips = geom->getITOFNumberOfChips();
    const int firstChip = geom->getIOTOFFirstChipIndex(0);
    const int lastChip = firstChip + nChips - 1;
    const auto& specs = o2::iotof::ChipSpecificsParam::Instance();
    const double area = specs.ActiveMatrixSizeRows() *
                        specs.ActiveMatrixSizeCols();

    if (nChips <= 0 || !std::isfinite(area) || area <= 0. ||
        !std::isfinite(interactionRate) || interactionRate <= 0.) return;

    // Eta geometrico e gruppi di chip equivalenti su stave diverse
    struct ChipData {
        int index;
        int stave;
        double eta;
    };
    using GroupKey = std::tuple<int,int,int,int>;
    std::map<GroupKey, std::vector<ChipData>> groups;
    std::set<int> staves;
    const o2::math_utils::Point3D<float> local(0.f, 0.f, 0.f);

    for (int id = firstChip; id <= lastChip; ++id) {
        const auto global = geom->getMatrixL2G(id) * local;
        const double r = std::hypot(global.X(), global.Y());
        if (!std::isfinite(r) || r <= 0.) return;
        const double eta = std::asinh(global.Z()/r);
        if (!std::isfinite(eta)) return;

        int layer, stave, substave, module, chip;
        if (!geom->getIOTOFChipId(id, layer, stave, substave, module, chip))
            return;

        groups[{layer, substave, module, chip}].push_back(
            {id-firstChip, stave, eta});
        staves.insert(stave);
    }

    // Stessi gruppi della precedente analisi dei digit
    if (staves.size() != 28 || groups.size() != 84) {
        std::cerr << "Geometria diversa da quella attesa\n";
        return;
    }
    for (const auto& entry : groups) {
        const auto& group = entry.second;
        std::set<int> groupStaves;
        double etaMin = group.front().eta, etaMax = etaMin;
        for (const auto& chip : group) {
            groupStaves.insert(chip.stave);
            etaMin = std::min(etaMin, chip.eta);
            etaMax = std::max(etaMax, chip.eta);
        }
        if (group.size() != 28 || groupStaves != staves ||
            etaMax - etaMin > 1.e-5) {
            std::cerr << "Gruppo geometrico non coerente\n";
            return;
        }
    }

    std::cout << "Chip ITOF: " << nChips << "\nArea attiva: " << area
              << " cm2\nGruppi: " << groups.size() << "\n";

    TGraphErrors* gCluster[nConfigs] = {};
    TGraphErrors* gDigit[nConfigs] = {};
    double ymax = 0.;

    // Loop sulle quattro configurazioni
    for (int k = 0; k < nConfigs; ++k) {
        const std::string folder = folders[k];
        auto* context = o2::steer::DigitizationContext::loadFromFile(
            (folder + "/collisioncontext.root").c_str());
        if (!context || context->getEventRecords().empty()) {
            std::cerr << "Collision context non valido: " << folder << '\n';
            return;
        }
        const double nColl = context->getEventRecords().size();
        const double norm = interactionRate / (nColl * area);

        // Conteggio dei cluster e dei digit per chip
        std::vector<long long> nCluster(nChips, 0), nDigit(nChips, 0);
        long long totalClusters = 0, totalDigits = 0;
        long long clustersITOF = 0, digitsITOF = 0;

        {
            TFile file((folder + "/" + clusterFile).c_str(), "READ");
            TTree* tree = nullptr;
            if (!file.IsZombie()) file.GetObject("o2sim", tree);

            std::vector<o2::iotof::Cluster>* clusters = nullptr;
            if (!tree || tree->GetEntries() <= 0 ||
                tree->SetBranchAddress("TF3Cluster", &clusters) < 0) {
                std::cerr << "File/tree/branch cluster non trovato: "
                          << folder << "/" << clusterFile << '\n';
                return;
            }

            for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
                if (tree->GetEntry(i) <= 0 || !clusters) return;
                for (const auto& cluster : *clusters) {
                    ++totalClusters;
                    const int id = cluster.getChipID();
                    if (id < firstChip || id > lastChip) continue;
                    ++nCluster[id-firstChip];
                    ++clustersITOF;
                }
            }
            tree->ResetBranchAddresses();
            delete clusters;
        }

        {
            TFile file((folder + "/tf3digits.root").c_str(), "READ");
            TTree* tree = nullptr;
            if (!file.IsZombie()) file.GetObject("o2sim", tree);

            std::vector<o2::iotof::Digit>* digits = nullptr;
            if (!tree || tree->GetEntries() <= 0 ||
                tree->SetBranchAddress("TF3Digit", &digits) < 0) {
                std::cerr << "File/tree/branch digit non trovato: " << folder << '\n';
                return;
            }

            for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
                if (tree->GetEntry(i) <= 0 || !digits) return;
                for (const auto& digit : *digits) {
                    ++totalDigits;
                    const int id = digit.getChipIndex();
                    if (id < firstChip || id > lastChip) continue;
                    ++nDigit[id-firstChip];
                    ++digitsITOF;
                }
            }
            tree->ResetBranchAddresses();
            delete digits;
        }

        gCluster[k] = new TGraphErrors();
        gDigit[k] = new TGraphErrors();
        gCluster[k]->SetName((std::string("gCluster") + names[k]).c_str());
        gDigit[k]->SetName((std::string("gDigit") + names[k]).c_str());

        // Media sulle 28 stave ed errore standard sulla media
        for (const auto& entry : groups) {
            const auto& group = entry.second;
            const double n = group.size();
            double eta = 0., meanC = 0., meanD = 0.;
            for (const auto& chip : group) {
                eta += chip.eta;
                meanC += nCluster[chip.index] * norm;
                meanD += nDigit[chip.index] * norm;
            }
            eta /= n;
            meanC /= n;
            meanD /= n;

            double sumC = 0., sumD = 0.;
            for (const auto& chip : group) {
                const double dc = nCluster[chip.index] * norm - meanC;
                const double dd = nDigit[chip.index] * norm - meanD;
                sumC += dc*dc;
                sumD += dd*dd;
            }
            const double errC = std::sqrt(sumC / (n*(n-1.)));
            const double errD = std::sqrt(sumD / (n*(n-1.)));

            const int p = gCluster[k]->GetN();
            gCluster[k]->SetPoint(p, eta, meanC);
            gCluster[k]->SetPointError(p, 0., errC);
            gDigit[k]->SetPoint(p, eta, meanD);
            gDigit[k]->SetPointError(p, 0., errD);
            ymax = std::max(ymax, meanC+errC);
        }

        gCluster[k]->Sort();
        gDigit[k]->Sort();
        gCluster[k]->SetMarkerStyle(20);
        gCluster[k]->SetMarkerSize(.9);
        gCluster[k]->SetMarkerColor(colors[k]);
        gCluster[k]->SetLineColor(colors[k]);
        gDigit[k]->SetMarkerStyle(24);
        gDigit[k]->SetMarkerColor(colors[k]);
        gDigit[k]->SetLineColor(colors[k]);

        std::cout << "\n===== " << labels[k] << " =====\n"
                  << "Collisioni: " << nColl << '\n'
                  << "Digit TF3: " << totalDigits << '\n'
                  << "Cluster TF3: " << totalClusters << '\n'
                  << "Digit ITOF: " << digitsITOF << '\n'
                  << "Cluster ITOF: " << clustersITOF << '\n'
                  << "Cluster/digit ITOF: "
                  << (digitsITOF > 0 ? double(clustersITOF)/digitsITOF : 0.)
                  << '\n';
    }

    // Confronto delle clusterizzazioni
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    TCanvas* c = new TCanvas("cClusters", "Cluster rate", 1150, 800);
    c->SetLeftMargin(.15);
    c->SetTicks(1,1);
    c->DrawFrame(-2., 0., 2., std::max(1.,1.5*ymax),
                 ";#eta_{chip};Mean cluster rate (Hz/cm^{2})");

    TLegend* leg = new TLegend(.48,.13,.89,.35);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(.032);
    for (int k = 0; k < nConfigs; ++k) {
        gCluster[k]->Draw("P SAME");
        leg->AddEntry(gCluster[k], labels[k], "pe");
    }
    leg->Draw();

    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(.035);
    latex.DrawLatex(.18,.87,"ALICE 3 - ITOF");
    latex.DrawLatex(.18,.82,"Pb-Pb, #sqrt{s_{NN}} = 5.52 TeV");
    c->SaveAs("ClusterRateDensityVsEta.pdf");

    TFile out("ClusterRateVsEta.root", "RECREATE");
    if (out.IsZombie()) return;
    for (int k = 0; k < nConfigs; ++k) {
        gCluster[k]->Write();
        gDigit[k]->Write();
    }
    c->Write();
    out.Close();
}
