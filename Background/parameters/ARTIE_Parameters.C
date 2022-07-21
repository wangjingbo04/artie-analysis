#include "ARTIE_Parameters.h"

// TOF limits
Double_t _TOFMin = 1.E+3; // [ns]
Double_t _TOFMax = 1.E+7; // [ns]
Int_t _TOFBinsPerDecade = 250;
Int_t _NTOFBins;
Double_t *_TOFBins;

// enegrgy limits
Double_t _EMin = 1.E-5; // [MeV]
Double_t _EMax = 1.E+1; // [MeV]
Int_t _EBinsPerDecade = 500;
Int_t _NEBins;
Double_t *_EBins;

void SetARTIEParameters(TString type) {
    std::cout << "Applying ARTIE parameters settings ..." << std::endl;
    // tof
    vector<Double_t> x;
    _NTOFBins = 0;
    for (Double_t lx = TMath::Log10(_TOFMin); lx < TMath::Log10(_TOFMax); lx = lx + 1. / _TOFBinsPerDecade) {
        x.push_back(TMath::Power(10., lx));
        _NTOFBins++;
    }
    _NTOFBins--;
    _TOFBins = new Double_t[_NTOFBins + 1];
    for (Int_t i = 0; i < _NTOFBins + 1; ++i) {
        _TOFBins[i] = x[i];
    }

    if (type == "EXT")
        _EMin *= 1.E-3;

    // energy
    vector<Double_t> xx;
    _NEBins = 0;
    for (Double_t lx = TMath::Log10(_EMin); lx < TMath::Log10(_EMax); lx = lx + 1. / _EBinsPerDecade) {
        xx.push_back(TMath::Power(10., lx));
        _NEBins++;
    }
    _NEBins--;
    _EBins = new Double_t[_NEBins + 1];
    for (Int_t i = 0; i < _NEBins + 1; ++i) {
        _EBins[i] = xx[i];
    }
}

struct ARTIE_holder {
    TString type;
    Double_t Qbeam;
    TH1D *h_TOF;
    TH1D *h_TOF_log;
};

Double_t getTotInRange(TH1D *h, Double_t min, Double_t max) { // pass cumulative distribution
    if (min < 0)
        return h->GetBinContent(h->GetNbinsX() - 1);
    else
        return (h->GetBinContent(h->FindBin(max)) - h->GetBinContent(h->FindBin(min)));
}

struct ARTIE_xsec {
    TH1D *h_T;
    TH1D *h_T_log;
    TH1D *h_xsec;
    TH1D *h_xsec_log;
    TGraphAsymmErrors *g_T;
    TGraphAsymmErrors *g_xsec;
};

// ENDF
const Double_t Mn = 939.5654133;          // MeV/c2 from: https://physics.nist.gov/cgi-bin/cuu/Value?mn|search_for=neutron+mass
Double_t getTOF(Double_t E, Double_t L) { // E (MeV), L (m)
    Double_t Estar = E / Mn;
    return 1.E+9 * L * (1 + Estar) / TMath::C() / TMath::Sqrt(Estar * (2. + Estar)); // ns
}

const Double_t _Leff = 63.8;   // [m]
const Double_t _td = 0.42E-6;  // [s]
Double_t getTOF0(Double_t E) { // E (MeV)
    Double_t Estar = E / Mn;
    return 1.E+9 * (_Leff / TMath::C() / TMath::Sqrt(1. - 1. / TMath::Power(1 + Estar, 2.)) - _td); // ns
}

Double_t getTOF1(Double_t E, Double_t Leff, Double_t td) { // E (MeV), Leff (m), td (s)
    Double_t Estar = E / Mn;
    return 1.E+9 * (Leff / TMath::C() / TMath::Sqrt(1. - 1. / TMath::Power(1 + Estar, 2.)) - td); // ns
}

Int_t IsotopesN;
vector<Double_t> IsotopesFrac;
vector<TGraph *> IsotopesGraph;
void setUpXsecParameters(Int_t n, vector<Double_t> f, vector<TGraph *> g) {
    IsotopesN = n;
    IsotopesFrac = f;
    IsotopesGraph = g;
}

Double_t getXsec(Double_t ene) {
    Double_t xsec = 0.;
    for (Int_t i = 0; i < IsotopesN; ++i) {
        xsec += IsotopesFrac[i] * IsotopesGraph[i]->Eval(ene);
    }

    return xsec;
}

vector<TH1D *> h_moderator_py;
vector<Double_t> median_moderator_py;
vector<Bool_t> isGood;
TH2D *h_moderator;
void SetLANLModerator() {
    std::cout << "Applying LANL moderator parameters settings ..." << std::endl;
    TFile *fModerator = new TFile("../parameters/resolution13a.root", "READ");
    h_moderator = (TH2D *)fModerator->Get("tally15");
    for (Int_t b = 1; b <= h_moderator->GetNbinsX(); ++b) {
        TH1D *h_py = (TH1D *)h_moderator->ProjectionY(Form("h_py_%d", b - 1), b, b);
        h_moderator_py.push_back(h_py);
        isGood.push_back(h_py->Integral() > 0.);
        Double_t median, q = 0.5; // 0.5 for "median"
        h_py->ComputeIntegral();  // just a precaution
        h_py->GetQuantiles(1, &median, &q);
        median_moderator_py.push_back(median);
        // Double_t mean = h_py->GetMean();
        // cout << b << '\t' << h_py->GetName() << '\t' << h_py->GetRandom() << '\t' << median << '\t' << mean << '\n';
    }
}

TH1D *h_N0;
void SetLANLBeamProfile() {
    std::cout << "Applying LANL beam profile settings ..." << std::endl;
    TFile *fModerator = new TFile("../parameters/resolution13a.root", "READ");
    TGraphErrors *gEn = (TGraphErrors *)fModerator->Get("tally5");
    h_N0 = new TH1D("h_N0", "; E_{n} (MeV); evts.", _NEBins, _EBins);
    for (Int_t b = 1; b <= _NEBins; ++b) {
        h_N0->SetBinContent(b, gEn->Eval(1.E+6 * h_N0->GetXaxis()->GetBinCenterLog(b)));
    }
}

const Double_t QbeamMin = 2600.; // from Tyler