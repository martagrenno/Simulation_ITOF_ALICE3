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
#include "SimulationDataFormat/MCCompLabel.h"
#include "SimulationDataFormat/ConstMCTruthContainer.h"
#include "SimulationDataFormat/IOMCTruthContainerView.h"
#include "SimulationDataFormat/DigitizationContext.h"
#include "DataFormatsIOTOF/Digit.h"
#include "IOTOFBase/GeometryTGeo.h"
#include "IOTOFBase/IOTOFBaseParam.h"
#include "MathUtils/Utils.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace {
using Counts = std::vector<long long>;
struct Sample {
    Counts perEvent, perChip;
    long long total = 0, unknown = 0, mixed = 0, multiLabel = 0;
    Sample(int nEvents, int nChips): perEvent(nEvents,0), perChip(nChips,0) {}
};
long long sum(const Counts& v) { return std::accumulate(v.begin(),v.end(),0LL); }

// Verifico la corrispondenza uno a uno tra eventi MC e collisioni.
bool readContext(const std::string& path, int nEvents, std::vector<double>& times) {
    auto* ctx = o2::steer::DigitizationContext::loadFromFile(path.c_str());
    if (!ctx) { std::cerr << "Context non trovato: " << path << '\n'; return false; }
    const auto& records = ctx->getEventRecords();
    const auto& parts = ctx->getEventParts();
    if (records.size() != parts.size() || records.size() != static_cast<size_t>(nEvents)) {
        std::cerr << "Numero collisioni non coerente: " << path << '\n'; return false;
    }
    times.assign(nEvents,0.);
    std::vector<bool> seen(nEvents,false);
    for (size_t i=0;i<parts.size();++i) {
        if (parts[i].size()!=1) { std::cerr << "Collisione con piu componenti o vuota\n"; return false; }
        const auto& p=parts[i][0];
        if (p.sourceID!=0 || p.entryID<0 || p.entryID>=nEvents || seen[p.entryID]) {
            std::cerr << "Evento MC non valido o ripetuto\n"; return false;
        }
        seen[p.entryID]=true;
        times[p.entryID]=records[i].getTimeNS();
        if (!std::isfinite(times[p.entryID])) return false;
    }
    return true;
}

// Conto ogni digit ITOF una volta. Per evento richiedo label valide
// tutte riferite allo stesso evento MC (anche se le tracce sono diverse).
bool readDigits(const std::string& path, int first, const std::vector<size_t>& nTracks, Sample& s) {
    std::unique_ptr<TFile> f(TFile::Open(path.c_str()));
    if (!f || f->IsZombie()) { std::cerr << "File non valido: " << path << '\n'; return false; }
    TTree* t=nullptr; f->GetObject("o2sim",t);
    if (!t || t->GetEntries()<=0) return false;
    std::vector<o2::iotof::Digit>* digits=nullptr;
    o2::dataformats::IOMCTruthContainerView* view=nullptr;
    if (t->SetBranchAddress("TF3Digit",&digits)<0 || t->SetBranchAddress("TF3DigitMCTruth",&view)<0) return false;
    for (long long e=0;e<t->GetEntries();++e) {
        if (t->GetEntry(e)<=0 || !digits || !view) return false;
        o2::dataformats::ConstMCTruthContainer<o2::MCCompLabel> truth;
        view->copyandflatten(truth);
        if (truth.getIndexedSize()!=digits->size()) { std::cerr << "Dimensione MCTruth non coerente\n"; return false; }
        for (size_t i=0;i<digits->size();++i) {
            int chip=(*digits)[i].getChipIndex()-first;
            if (chip<0 || chip>=static_cast<int>(s.perChip.size())) continue;
            ++s.total; ++s.perChip[chip];
            const auto labs=truth.getLabels(i);
            if (labs.size()>1) ++s.multiLabel;
            std::set<int> events;
            bool invalid=false;
            for (const auto& lab:labs) {
                if (!lab.isValid() || lab.getSourceID()!=0) { invalid=true; continue; }
                const int ev=lab.getEventID(), tr=lab.getTrackID();
                if (ev<0 || ev>=static_cast<int>(nTracks.size()) || tr<0 || static_cast<size_t>(tr)>=nTracks[ev]) { invalid=true; continue; }
                events.insert(ev);
            }
            if (invalid || events.empty()) ++s.unknown;
            else if (events.size()>1) ++s.mixed;
            else ++s.perEvent[*events.begin()];
        }
    }
    return sum(s.perChip)==s.total && sum(s.perEvent)+s.unknown+s.mixed==s.total;
}

void report(const char* label,const Sample& s) {
    const double n=s.perEvent.size(), mean=sum(s.perEvent)/n;
    double ss=0.; for (auto v:s.perEvent) ss+=(v-mean)*(v-mean);
    std::cout << "\n=== " << label << " ===\nTotale ITOF: " << s.total
              << "\nAttribuiti a un evento: " << sum(s.perEvent)
              << "\nNon attribuibili: " << s.unknown << "\nPiu collisioni: " << s.mixed
              << "\nDigit con piu label: " << s.multiLabel
              << "\nTotale / collisioni: " << s.total/n
              << "\nMedia attribuita: " << mean << "\nRMS tra collisioni (popolazione): " << std::sqrt(ss/n) << '\n';
}
const int colors[3]={kGreen+2,kRed,kBlue};
const char* labels[3]={"Hits","Digits mask 0","Digits standard"};
const char* keys[3]={"Hits","Mask0","Standard"};
void style(TH1D* h,int k) { h->SetDirectory(nullptr); h->SetLineColor(colors[k]); h->SetLineWidth(2); h->SetStats(false); }
void legend(const std::array<TH1D*,3>& h) {
    auto* l=new TLegend(.60,.72,.88,.88); l->SetBorderSize(0); l->SetFillStyle(0);
    for(int k=0;k<3;++k) l->AddEntry(h[k],labels[k],"l"); l->Draw();
}
}

void CompareHitDigitPerCollision() {
    gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
    if (!TGeoManager::Import("../o2sim_geometry.root")) return;
    auto* geom=o2::iotof::GeometryTGeo::Instance();
    geom->fillMatrixCache(o2::math_utils::bit2Mask(o2::math_utils::TransformType::L2G));
    const int first=geom->getIOTOFFirstChipIndex(0), nChips=geom->getITOFNumberOfChips();
    const auto& specs=o2::iotof::ChipSpecificsParam::Instance();
    const double area=specs.ActiveMatrixSizeRows()*specs.ActiveMatrixSizeCols();
    if(nChips<=0 || area<=0.) return;
    std::unique_ptr<TFile> hf(TFile::Open("../o2sim_HitsTF3.root")), kf(TFile::Open("../o2sim_Kine.root"));
    if(!hf || hf->IsZombie() || !kf || kf->IsZombie()) return;
    TTree *ht=nullptr,*kt=nullptr; hf->GetObject("o2sim",ht); kf->GetObject("o2sim",kt);
    if(!ht || !kt || ht->GetEntries()<=0 || ht->GetEntries()!=kt->GetEntries()) return;
    const int nEvents=ht->GetEntries();
    std::vector<double> times0,timesStd;
    if(!readContext("../Results_mask_0/collisioncontext.root",nEvents,times0) ||
       !readContext("../Results_mask_standard/collisioncontext.root",nEvents,timesStd)) return;
    int different=0; for(int e=0;e<nEvents;++e) if(std::abs(times0[e]-timesStd[e])>1e-6) ++different;
    std::cout << "Collisioni: " << nEvents << "\nChip ITOF: " << nChips << "\nArea chip: " << area
              << " cm2\nEventi con tempi differenti: " << different << '\n';
    if(different) std::cout << "ATTENZIONE: confronto non isolato della sola masking window\n";
    std::array<Sample,3> samples={Sample(nEvents,nChips),Sample(nEvents,nChips),Sample(nEvents,nChips)};
    auto& hits=samples[0];
    std::vector<o2::itsmft::Hit>* hv=nullptr;
    std::vector<o2::MCTrack>* tv=nullptr;
    if(ht->SetBranchAddress("TF3Hit",&hv)<0 || kt->SetBranchAddress("MCTrack",&tv)<0) return;
    std::vector<size_t> nTracks(nEvents);
    // Una entry delle hit corrisponde a un evento MC.
    for(int e=0;e<nEvents;++e) {
        if(ht->GetEntry(e)<=0 || kt->GetEntry(e)<=0 || !hv || !tv) return;
        nTracks[e]=tv->size();
        for(const auto& hit:*hv) {
            int chip=hit.GetDetectorID()-first;
            if(chip<0 || chip>=nChips) continue;
            ++hits.total; ++hits.perEvent[e]; ++hits.perChip[chip];
        }
    }
    if(sum(hits.perEvent)!=hits.total || sum(hits.perChip)!=hits.total) return;
    if(!readDigits("../Results_mask_0/tf3digits.root",first,nTracks,samples[1]) ||
       !readDigits("../Results_mask_standard/tf3digits.root",first,nTracks,samples[2])) return;
    for(int k=0;k<3;++k) report(labels[k],samples[k]);
    if(nEvents==400 && (hits.total!=1646592 || samples[1].total!=2021318 || samples[2].total!=1462068))
        std::cout << "ATTENZIONE: conteggi diversi dal campione precedente\n";
    // Gruppi geometrici come nelle macro precedenti.
    struct Chip {int i,stave; double eta;};
    std::map<std::tuple<int,int,int,int>,std::vector<Chip>> groups;
    for(int i=0;i<nChips;++i) {
        const int id=first+i;
        const o2::math_utils::Point3D<float> local(0.f,0.f,0.f);
        const auto p=geom->getMatrixL2G(id)*local;
        const double r=std::hypot(p.X(),p.Y()); if(r<=0.) return;
        const double eta=std::asinh(p.Z()/r);
        int layer,stave,substave,module,chip;
        if(!std::isfinite(eta) || !geom->getIOTOFChipId(id,layer,stave,substave,module,chip)) return;
        groups[std::make_tuple(layer,substave,module,chip)].push_back({i,stave,eta});
    }
    if(groups.size()!=84) { std::cerr << "Numero gruppi non valido\n"; return; }
    for(const auto& entry:groups) {
        const auto& chips=entry.second; std::set<int> staves;
        double lo=chips.front().eta,hi=lo;
        for(const auto& c:chips) { staves.insert(c.stave); lo=std::min(lo,c.eta); hi=std::max(hi,c.eta); }
        if(chips.size()!=28 || staves.size()!=28 || hi-lo>1e-5) { std::cerr << "Gruppo geometrico non valido\n"; return; }
    }
    TFile out("CompareHitDigitPerCollision.root","RECREATE"); if(out.IsZombie()) return;
    std::array<TGraphErrors*,3> graphs{};
    double ymax=0.;
    for(int k=0;k<3;++k) {
        auto* g=new TGraphErrors(); graphs[k]=g; g->SetName((std::string("gPerCollision")+keys[k]).c_str());
        g->SetMarkerColor(colors[k]); g->SetLineColor(colors[k]); g->SetMarkerStyle(20); g->SetMarkerSize(.9);
        int j=0;
        for(const auto& entry:groups) {
            const auto& chips=entry.second; const double n=chips.size(); double eta=0.,mean=0.,ss=0.;
            for(const auto& c:chips) { eta+=c.eta; mean+=samples[k].perChip[c.i]/(nEvents*area); }
            eta/=n; mean/=n;
            for(const auto& c:chips) ss+=std::pow(samples[k].perChip[c.i]/(nEvents*area)-mean,2);
            const double err=std::sqrt(ss/(n-1.)/n);
            g->SetPoint(j,eta,mean); g->SetPointError(j,0.,err); ++j; ymax=std::max(ymax,mean+err);
        }
        g->Sort(); g->Write();
    }
    auto* cEta=new TCanvas("cEta","Mean per collision",1100,800);
    cEta->SetLeftMargin(.15); cEta->SetBottomMargin(.12); cEta->SetTicks(1,1);
    auto* frame=cEta->DrawFrame(-2.,0.,2.,1.2*std::max(ymax,1e-9));
    frame->SetTitle(";#eta_{chip};Mean signals per collision (cm^{-2})"); frame->GetYaxis()->SetTitleOffset(1.5);
    auto* le=new TLegend(.60,.17,.88,.35); le->SetBorderSize(0); le->SetFillStyle(0);
    for(int k=0;k<3;++k) { graphs[k]->Draw("P SAME"); le->AddEntry(graphs[k],labels[k],"pe"); } le->Draw();
    cEta->SaveAs("CompareMeanHitDigitPerCollisionVsEta.pdf"); cEta->Write();
    // Conteggio per Event ID, non per entry del tree dei digit.
    std::array<TH1D*,3> perEvent{},dist{};
    long long maxCount=0; for(const auto& s:samples) for(auto v:s.perEvent) maxCount=std::max(maxCount,v);
    const double xMax=std::max(1.,1.05*(maxCount+1.));
    double maxDist=0.;
    for(int k=0;k<3;++k) {
        perEvent[k]=new TH1D((std::string("hEvent")+keys[k]).c_str(),";MC event ID;Number of signals",nEvents,-.5,nEvents-.5);
        dist[k]=new TH1D((std::string("hMultiplicity")+keys[k]).c_str(),";Number of signals per collision;Fraction of collisions",80,0.,xMax);
        style(perEvent[k],k); style(dist[k],k);
        for(int e=0;e<nEvents;++e) { perEvent[k]->SetBinContent(e+1,samples[k].perEvent[e]); dist[k]->Fill(samples[k].perEvent[e]); }
        dist[k]->Scale(1./nEvents); maxDist=std::max(maxDist,dist[k]->GetMaximum());
        perEvent[k]->Write(); dist[k]->Write();
    }
    auto* ce=new TCanvas("cEvents","Signals per collision",1200,750);
    ce->SetLeftMargin(.13); ce->SetTicks(1,1); perEvent[0]->SetMinimum(0.); perEvent[0]->SetMaximum(1.25*xMax);
    for(int k=0;k<3;++k) perEvent[k]->Draw(k==0?"HIST":"HIST SAME"); legend(perEvent);
    ce->SaveAs("CompareHitDigitByEvent.pdf"); ce->Write();
    auto* cd=new TCanvas("cMultiplicity","Multiplicity",1100,750);
    cd->SetLeftMargin(.13); cd->SetTicks(1,1); dist[0]->SetMinimum(0.); dist[0]->SetMaximum(1.25*std::max(maxDist,1e-9));
    for(int k=0;k<3;++k) dist[k]->Draw(k==0?"HIST":"HIST SAME"); legend(dist);
    cd->SaveAs("CompareHitDigitMultiplicity.pdf"); cd->Write();
    out.Close(); std::cout << "\nAnalisi terminata\n";
}
