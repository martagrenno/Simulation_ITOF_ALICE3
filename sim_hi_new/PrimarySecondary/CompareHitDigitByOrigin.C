#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TStyle.h>
#include <TGeoManager.h>
#include <TMCProcess.h>
#include "SimulationDataFormat/MCTrack.h"
#include "SimulationDataFormat/MCCompLabel.h"
#include "SimulationDataFormat/ConstMCTruthContainer.h"
#include "SimulationDataFormat/IOMCTruthContainerView.h"
#include "SimulationDataFormat/DigitizationContext.h"
#include "DataFormatsIOTOF/Digit.h"
#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "MathUtils/Utils.h"
#include <array>
#include <vector>
#include <map>
#include <set>
#include <tuple>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <memory>
#include <string>
#include <cstdint>

namespace {
// Ogni segnale entra nel totale e in una sola categoria esclusiva.
// Secondary e derivata da Decay + NonDecay; Mixed resta separata.
enum Category { Total, Primary, Decay, NonDecay, Unknown, Mixed, Secondary, NC };
using Counts = std::array<long long, NC>;
using ChipCounts = std::vector<Counts>;
using Graphs = std::array<TGraphErrors*, NC>;
const char* names[NC] = {"Total", "Primary", "Decay", "NonDecay", "Unknown", "Mixed", "Secondary"};
const char* titles[NC] = {"Total", "Primary", "Decay secondaries", "Non-decay secondaries", "Unclassified", "Mixed", "Secondary"};
const int colors[NC] = {kBlack, kBlue, kRed, kGreen+2, kGray+2, kMagenta+1, kOrange+7};

// Stesso criterio della macro HitRateDecayITOF.C.
Category classify(const o2::MCTrack& t) {
    if (t.isPrimary()) return Primary;
    if (t.getProcess() == TMCProcess::kPDecay) return Decay;
    return NonDecay;
}

Counts sumCounts(const ChipCounts& counts) {
    Counts sums{};
    for (const auto& c : counts)
        for (int k = 0; k < NC; ++k) sums[k] += c[k];
    return sums;
}

bool checkCounts(ChipCounts& counts, const char* label, int nEvents) {
    for (auto& c : counts) {
        // Secondary e una categoria derivata: non la sommo una seconda volta.
        c[Secondary] = c[Decay] + c[NonDecay];
        long long sum = 0;
        for (int k = 1; k < Secondary; ++k) sum += c[k];
        if (sum != c[Total]) {
            std::cerr << "Conteggi inconsistenti: " << label << '\n';
            return false;
        }
    }
    const auto sums = sumCounts(counts);
    std::cout << "\n=== " << label << " ===\n";
    for (int k = 0; k < NC; ++k)
        std::cout << names[k] << ": " << sums[k] << " ; per collisione: "
                  << double(sums[k])/nEvents << '\n';
    return true;
}

// Controllo che ciascun evento MC sia presente una sola volta.
// Questa analisi assume una sola componente source 0 per collisione.
bool readContext(const std::string& path, int nEvents, std::vector<double>& times) {
    auto* ctx = o2::steer::DigitizationContext::loadFromFile(path.c_str());
    if (!ctx) { std::cerr << "Context non trovato: " << path << '\n'; return false; }
    const auto& records = ctx->getEventRecords();
    const auto& parts = ctx->getEventParts();
    if (records.size() != parts.size() || records.size() != static_cast<size_t>(nEvents)) {
        std::cerr << "Numero collisioni non coerente: " << path << '\n'; return false;
    }
    times.assign(nEvents, 0.);
    std::vector<bool> seen(nEvents, false);
    for (size_t i = 0; i < parts.size(); ++i) {
        if (parts[i].size() != 1) { std::cerr << "Collisione con piu componenti o vuota\n"; return false; }
        const auto& p = parts[i][0];
        if (p.sourceID != 0 || p.entryID < 0 || p.entryID >= nEvents || seen[p.entryID]) {
            std::cerr << "Evento MC non valido o ripetuto\n"; return false;
        }
        seen[p.entryID] = true;
        times[p.entryID] = records[i].getTimeNS();
        if (!std::isfinite(times[p.entryID])) return false;
    }
    return true;
}

// Leggo i digit e tutte le label, non soltanto la prima.
bool readDigits(const std::string& path, int firstChip, ChipCounts& counts,
                const std::vector<std::vector<uint8_t>>& categories) {
    std::unique_ptr<TFile> file(TFile::Open(path.c_str()));
    if (!file || file->IsZombie()) { std::cerr << "File non valido: " << path << '\n'; return false; }
    TTree* tree = nullptr;
    file->GetObject("o2sim", tree);
    if (!tree || tree->GetEntries() <= 0) return false;
    std::vector<o2::iotof::Digit>* digits = nullptr;
    o2::dataformats::IOMCTruthContainerView* view = nullptr;
    if (tree->SetBranchAddress("TF3Digit", &digits) < 0 ||
        tree->SetBranchAddress("TF3DigitMCTruth", &view) < 0) return false;
    long long noLabel = 0, multiLabel = 0, badLabel = 0, totalITOF = 0;
    for (long long e = 0; e < tree->GetEntries(); ++e) {
        if (tree->GetEntry(e) <= 0 || !digits || !view) return false;
        o2::dataformats::ConstMCTruthContainer<o2::MCCompLabel> truth;
        view->copyandflatten(truth);
        if (truth.getIndexedSize() != digits->size()) {
            std::cerr << "Numero indici MCTruth diverso dal numero digit\n"; return false;
        }
        for (size_t i = 0; i < digits->size(); ++i) {
            const int chip = (*digits)[i].getChipIndex() - firstChip;
            if (chip < 0 || chip >= static_cast<int>(counts.size())) continue;
            ++totalITOF;
            auto& c = counts[chip];
            ++c[Total];
            const auto labs = truth.getLabels(i);
            if (labs.size() == 0) { ++noLabel; ++c[Unknown]; continue; }
            if (labs.size() > 1) ++multiLabel;
            std::set<int> types;
            bool invalid = false;
            for (const auto& lab : labs) {
                if (!lab.isValid() || lab.getSourceID() != 0) { invalid = true; continue; }
                const int ev = lab.getEventID(), tr = lab.getTrackID();
                if (ev < 0 || ev >= static_cast<int>(categories.size()) || tr < 0 ||
                    static_cast<size_t>(tr) >= categories[ev].size()) { invalid = true; continue; }
                types.insert(categories[ev][tr]);
            }
            if (invalid || types.empty()) { ++badLabel; ++c[Unknown]; }
            else if (types.size() > 1) ++c[Mixed];
            else ++c[*types.begin()]; // piu label della stessa categoria: conto una volta
        }
    }
    std::cout << "\n" << path << "\nDigit ITOF: " << totalITOF
              << "\nSenza label: " << noLabel << "\nCon piu label: " << multiLabel
              << "\nCon label non valide: " << badLabel << '\n';
    return sumCounts(counts)[Total] == totalITOF;
}

struct Chip { int index; double eta; int stave; };
using Groups = std::map<std::tuple<int,int,int,int>, std::vector<Chip>>;

// Stessa media sulle stave e stesso errore sulla media delle hit originali.
Graphs makeGraphs(const ChipCounts& counts, const Groups& groups,
                  double factor, const std::string& prefix, bool digit) {
    Graphs graphs{};
    for (int k = 0; k < NC; ++k) {
        auto* g = new TGraphErrors();
        g->SetName((prefix + names[k]).c_str());
        g->SetMarkerColor(colors[k]); g->SetLineColor(colors[k]);
        g->SetMarkerStyle(digit ? 24 : 20); g->SetMarkerSize(0.85);
        graphs[k] = g;
    }
    int point = 0;
    for (const auto& entry : groups) {
        const auto& chips = entry.second;
        const double n = chips.size();
        double eta = 0.;
        std::array<double, NC> mean{}, var{};
        for (const auto& chip : chips) {
            eta += chip.eta;
            for (int k = 0; k < NC; ++k) mean[k] += counts[chip.index][k]*factor;
        }
        eta /= n;
        for (auto& m : mean) m /= n;
        for (const auto& chip : chips)
            for (int k = 0; k < NC; ++k)
                var[k] += std::pow(counts[chip.index][k]*factor-mean[k], 2);
        for (int k = 0; k < NC; ++k) {
            graphs[k]->SetPoint(point, eta, mean[k]);
            graphs[k]->SetPointError(point, 0., std::sqrt(var[k]/(n-1.)/n));
        }
        ++point;
    }
    for (auto* g : graphs) g->Sort();
    return graphs;
}

// Tre curve per ogni popolazione; i punti nulli restano nel file ROOT.
void drawComparison(const Graphs& hits, const Graphs& mask0,
                    const Graphs& standard, Category category,
                    const std::string& name) {
    auto* c = new TCanvas(name.c_str(), name.c_str(), 1150, 800);
    c->SetTicks(1,1);
    c->SetLeftMargin(0.15);
    c->SetBottomMargin(0.12);
    c->SetLogy();
    auto* gh = hits[category];
    auto* g0 = mask0[category];
    auto* gs = standard[category];
    gh->SetMarkerColor(kGreen+2); gh->SetLineColor(kGreen+2);
    g0->SetMarkerColor(kRed); g0->SetLineColor(kRed);
    gs->SetMarkerColor(kBlue); gs->SetLineColor(kBlue);
    double ymin = 1e100, ymax = 0.;
    for (auto* g : {gh,g0,gs}) {
        g->SetMarkerStyle(20);
        g->SetMarkerSize(0.9);
        for (int p = 0; p < g->GetN(); ++p) {
            double x,y; g->GetPoint(p,x,y);
            if (y > 0.) {
                const double low = y-g->GetErrorY(p);
                ymin = std::min(ymin, low > 0. ? low : y);
                ymax = std::max(ymax, y+g->GetErrorY(p));
            }
        }
    }
    if (ymax <= 0.) {
        std::cerr << "Nessun punto positivo: " << name << '\n';
        delete c; return;
    }
    const double lower = std::pow(10., std::floor(std::log10(ymin/1.2)));
    const double upper = std::pow(10., std::ceil(std::log10(ymax*2.)));
    auto* frame = c->DrawFrame(-2., lower, 2., upper);
    frame->SetTitle(";#eta_{chip};Mean signal rate (Hz/cm^{2})");
    frame->GetYaxis()->SetTitleOffset(1.5);
    gh->Draw("P SAME"); g0->Draw("P SAME"); gs->Draw("P SAME");
    auto* leg = new TLegend(0.55,0.70,0.88,0.89);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    leg->SetHeader(titles[category]);
    leg->AddEntry(gh,"Hits","pe");
    leg->AddEntry(g0,"Digits mask 0","pe");
    leg->AddEntry(gs,"Digits standard","pe");
    leg->Draw(); c->Modified(); c->Update();
    c->SaveAs((name+".pdf").c_str()); c->Write();
}

// Grafico riassuntivo: colore = origine, simbolo = tipo di segnale.
// Uso copie per non cambiare lo stile dei quattro grafici precedenti.
void drawSummary(const Graphs& hits, const Graphs& mask0,
                 const Graphs& standard) {
    const std::string name = "CompareAllHitDigitByOriginVsEta";
    const std::array<Category, 3> origins = {Primary, Decay, NonDecay};
    const std::array<const Graphs*, 3> signals = {&hits, &mask0, &standard};
    const char* signalNames[] = {"Hits", "Digits mask 0", "Digits standard"};
    const int markers[] = {20, 25, 26}; // cerchio pieno, quadrato e triangolo vuoti
    std::array<std::array<TGraphErrors*, 3>, 3> summary{};
    double ymin = 1e100, ymax = 0.;

    for (int i = 0; i < 3; ++i) {
        const Category category = origins[i];
        for (int j = 0; j < 3; ++j) {
            auto* original = (*signals[j])[category];
            auto* g = static_cast<TGraphErrors*>(original->Clone(
                (std::string(original->GetName()) + "Summary").c_str()));
            summary[i][j] = g;
            g->SetMarkerColor(colors[category]);
            g->SetLineColor(colors[category]);
            g->SetMarkerStyle(markers[j]);
            g->SetMarkerSize(0.9);
            for (int p = 0; p < g->GetN(); ++p) {
                double x, y;
                g->GetPoint(p, x, y);
                if (y > 0.) {
                    const double low = y - g->GetErrorY(p);
                    ymin = std::min(ymin, low > 0. ? low : y);
                    ymax = std::max(ymax, y + g->GetErrorY(p));
                }
            }
        }
    }
    if (ymax <= 0.) {
        std::cerr << "Nessun punto positivo nel grafico riassuntivo\n";
        for (const auto& row : summary) for (auto* g : row) delete g;
        return;
    }

    auto* c = new TCanvas(name.c_str(), name.c_str(), 1400, 850);
    c->SetTicks(1,1);
    c->SetLeftMargin(0.15);
    c->SetRightMargin(0.27); // spazio per le legende fuori dal grafico
    c->SetBottomMargin(0.12);
    c->SetLogy();
    const double lower = std::pow(10., std::floor(std::log10(ymin/1.2)));
    const double upper = std::pow(10., std::ceil(std::log10(ymax*2.)));
    auto* frame = c->DrawFrame(-2., lower, 2., upper);
    frame->SetTitle(";#eta_{chip};Mean signal rate (Hz/cm^{2})");
    frame->GetYaxis()->SetTitleOffset(1.5);

    // Disegno tutti i punti con le barre di errore originali.
    for (const auto& row : summary)
        for (auto* g : row) g->Draw("P SAME");

    // Legenda dei colori: stesso simbolo per tutte le origini.
    auto* legOrigin = new TLegend(0.745,0.65,0.99,0.89);
    legOrigin->SetBorderSize(0); legOrigin->SetFillStyle(0);
    legOrigin->SetTextSize(0.027);
    legOrigin->SetHeader("Particle origin");
    for (int i = 0; i < 3; ++i)
        legOrigin->AddEntry(summary[i][0], titles[origins[i]], "p");
    legOrigin->Draw();

    // Legenda dei simboli: uso marker neri, indipendenti dall'origine.
    auto* legType = new TLegend(0.745,0.38,0.99,0.62);
    legType->SetBorderSize(0); legType->SetFillStyle(0);
    legType->SetTextSize(0.027);
    legType->SetHeader("Signal type");
    for (int j = 0; j < 3; ++j) {
        auto* entry = legType->AddEntry(static_cast<TObject*>(nullptr),
                                        signalNames[j], "p");
        entry->SetMarkerColor(kBlack);
        entry->SetMarkerStyle(markers[j]);
        entry->SetMarkerSize(0.9);
    }
    legType->Draw();

    c->Modified(); c->Update();
    c->SaveAs((name + ".pdf").c_str());
    c->Write();
    for (const auto& row : summary) for (auto* g : row) g->Write();
}

} // namespace

void CompareHitDigitByOrigin(double interactionRate = 100000.) {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    if (!std::isfinite(interactionRate) || interactionRate <= 0.) return;
    if (!TGeoManager::Import("../o2sim_geometry.root")) return;
    auto* geom = o2::iotof::GeometryTGeo::Instance();
    geom->fillMatrixCache(o2::math_utils::bit2Mask(o2::math_utils::TransformType::L2G));
    const int nChips = geom->getITOFNumberOfChips();
    const int first = geom->getIOTOFFirstChipIndex(0);
    const auto& specs = o2::iotof::ChipSpecificsParam::Instance();
    const double area = specs.ActiveMatrixSizeRows()*specs.ActiveMatrixSizeCols();
    if (nChips <= 0 || area <= 0.) return;
    std::unique_ptr<TFile> kine(TFile::Open("../o2sim_Kine.root"));
    std::unique_ptr<TFile> hitInput(TFile::Open("HitRateDecayITOF.root"));
    std::unique_ptr<TFile> hitSim(TFile::Open("../o2sim_HitsTF3.root"));
    if (!kine || kine->IsZombie() || !hitInput || hitInput->IsZombie() || !hitSim || hitSim->IsZombie()) return;
    TTree *kt = nullptr, *ht = nullptr;
    kine->GetObject("o2sim", kt); hitSim->GetObject("o2sim", ht);
    if (!kt || !ht || kt->GetEntries() <= 0 || kt->GetEntries() != ht->GetEntries()) return;
    const int nEvents = kt->GetEntries();
    std::vector<double> times0, timesStd;
    if (!readContext("../Results_mask_0/collisioncontext.root", nEvents, times0) ||
        !readContext("../Results_mask_standard/collisioncontext.root", nEvents, timesStd)) return;
    int differentTimes = 0;
    for (int i = 0; i < nEvents; ++i) if (std::abs(times0[i]-timesStd[i]) > 1e-6) ++differentTimes;
    std::cout << "Collisioni: " << nEvents << "\nChip: " << nChips << "\nArea chip: " << area
              << " cm2\nEventi con tempi diversi tra digitizzazioni: " << differentTimes << '\n';
    if (differentTimes) std::cout << "ATTENZIONE: confronto non isolato della sola masking window\n";

    // Recupero i conteggi grezzi delle hit, senza rileggere tutte le hit.
    ChipCounts hits(nChips), mask0(nChips), standard(nChips);
    const char* hnames[] = {"hHitsTotal", "hHitsPrimary", "hHitsDecay", "hHitsNonDecay", "hHitsInvalid"};
    for (int k = 0; k <= Unknown; ++k) {
        TH1D* h = nullptr; hitInput->GetObject(hnames[k], h);
        if (!h || h->GetNbinsX() != nChips || h->GetXaxis()->GetXmin() != first-0.5 ||
            h->GetXaxis()->GetXmax() != first+nChips-0.5 || h->GetBinContent(0) != 0 ||
            h->GetBinContent(nChips+1) != 0) { std::cerr << "Istogramma hit non coerente: " << hnames[k] << '\n'; return; }
        for (int i = 0; i < nChips; ++i) {
            const double v = h->GetBinContent(i+1);
            if (!std::isfinite(v) || v < 0 || v != std::floor(v)) return;
            hits[i][k] = static_cast<long long>(v);
        }
    }
    if (!checkCounts(hits, "Hits", nEvents)) return;
    // Verifica contro i conteggi gia validati per questo campione PbPb.
    if (nEvents == 400 && sumCounts(hits)[Total] != 1646592) {
        std::cout << "ATTENZIONE: conteggio hit diverso dal campione PbPb precedente\n";
    }

    // Memorizzo soltanto un byte per traccia, non tutte le MCTrack.
    std::vector<std::vector<uint8_t>> categories(nEvents);
    std::vector<o2::MCTrack>* tracks = nullptr;
    if (kt->SetBranchAddress("MCTrack", &tracks) < 0) return;
    for (int ev = 0; ev < nEvents; ++ev) {
        if (kt->GetEntry(ev) <= 0 || !tracks) return;
        auto& types = categories[ev]; types.reserve(tracks->size());
        for (const auto& tr : *tracks) types.push_back(classify(tr));
    }
    if (!readDigits("../Results_mask_0/tf3digits.root", first, mask0, categories) ||
        !readDigits("../Results_mask_standard/tf3digits.root", first, standard, categories)) return;
    if (!checkCounts(mask0, "Digits mask 0", nEvents) || !checkCounts(standard, "Digits standard", nEvents)) return;

    if (nEvents == 400 && (sumCounts(mask0)[Total] != 2021318 ||
                           sumCounts(standard)[Total] != 1462068)) {
        std::cout << "ATTENZIONE: conteggi digit diversi dal campione PbPb precedente\n";
    }
    // Raggruppo chip con la stessa posizione geometrica sulle diverse stave.
    Groups groups;
    for (int i = 0; i < nChips; ++i) {
        const int id = first+i;
        const o2::math_utils::Point3D<float> local(0.f,0.f,0.f);
        const auto p = geom->getMatrixL2G(id)*local;
        const double r = std::hypot(p.X(),p.Y());
        if (r <= 0.) return;
        const double eta = std::asinh(p.Z()/r);
        int layer, stave, substave, module, chip;
        if (!std::isfinite(eta) || !geom->getIOTOFChipId(id,layer,stave,substave,module,chip)) return;
        groups[std::make_tuple(layer,substave,module,chip)].push_back({i,eta,stave});
    }
    if (groups.size() != 84) { std::cerr << "Numero gruppi non valido\n"; return; }
    for (const auto& entry : groups) {
        std::set<int> staves;
        const auto& chips = entry.second;
        double emin = chips.front().eta, emax = emin;
        for (const auto& chip : chips) {
            staves.insert(chip.stave); emin = std::min(emin,chip.eta); emax = std::max(emax,chip.eta);
        }
        if (chips.size() != 28 || staves.size() != 28 || emax-emin > 1e-5) {
            std::cerr << "Gruppo geometrico non valido\n"; return;
        }
    }
    std::cout << "Gruppi geometrici: " << groups.size() << "\nControlli OK\n";
    TFile out("CompareHitDigitByOrigin.root", "RECREATE");
    if (out.IsZombie()) return;
    const double factor = interactionRate/(nEvents*area);
    auto gh = makeGraphs(hits, groups, factor, "gHitRate", false);
    auto g0 = makeGraphs(mask0, groups, factor, "gMask0Rate", true);
    auto gs = makeGraphs(standard, groups, factor, "gStandardRate", true);
    out.cd();
    drawComparison(gh,g0,gs,Primary,"ComparePrimaryHitDigitVsEta");
    drawComparison(gh,g0,gs,Secondary,"CompareSecondaryHitDigitVsEta");
    drawComparison(gh,g0,gs,Decay,"CompareDecayHitDigitVsEta");
    drawComparison(gh,g0,gs,NonDecay,"CompareNonDecayHitDigitVsEta");
    drawSummary(gh,g0,gs);
    for (const auto& set : {gh,g0,gs}) for (auto* g : set) g->Write();
    out.Close();
    std::cout << "\nAnalisi terminata\n";
}
