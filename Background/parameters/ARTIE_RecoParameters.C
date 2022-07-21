#include "ARTIE_RecoParameters.h"

TH2D *h_TOF_to_E;
vector<TH1D *> h_TOF_to_E_pxs;
vector<Bool_t> isGoods;
vector<TH1D *> h_TOF_to_E_pys;
vector<Bool_t> isGoodsy;
TGraph *g_TOF_Corrections;
TGraph *g_TOF_Corrections_invert;
void SetARTIERecoParameters() {
    std::cout << "Applying ARTIE RECO parameters settings ..." << std::endl;
    TFile *fMap = new TFile("../parameters/map_al6061.root", "READ");
    h_TOF_to_E = (TH2D *)fMap->Get("h_map_TOF_to_E");
    for (Int_t b = 1; b <= h_TOF_to_E->GetNbinsX(); ++b) {
        TH1D *h_TOF_to_E_px = (TH1D *)h_TOF_to_E->ProjectionY(Form("h_TOF_to_E_px_%d", b - 1), b, b);
        h_TOF_to_E_pxs.push_back(h_TOF_to_E_px);
        Bool_t isGood = h_TOF_to_E_px->Integral() > 0.;
        isGoods.push_back(isGood);
    }
    for (Int_t b = 1; b <= h_TOF_to_E->GetNbinsY(); ++b) {
        TH1D *h_TOF_to_E_py = (TH1D *)h_TOF_to_E->ProjectionX(Form("h_TOF_to_E_py_%d", b - 1), b, b);
        h_TOF_to_E_pys.push_back(h_TOF_to_E_py);
        Bool_t isGood = h_TOF_to_E_py->Integral() > 0.;
        isGoodsy.push_back(isGood);
    }

    TFile *fJingbo = new TFile("../parameters/TOF_Corrections.root", "READ");
    g_TOF_Corrections = (TGraph *)fJingbo->Get("TOF_Corrections");
    Int_t n_g_TOF_Corrections = g_TOF_Corrections->GetN();
    Double_t *x_g_TOF_Corrections = g_TOF_Corrections->GetX();
    Double_t *y_g_TOF_Corrections = g_TOF_Corrections->GetY();
    g_TOF_Corrections_invert = new TGraph(n_g_TOF_Corrections, y_g_TOF_Corrections, x_g_TOF_Corrections);
    g_TOF_Corrections_invert->SetName("g_TOF_Corrections_invert");
}

Double_t getEnergy(Double_t tof) { // [ns]
    Int_t xb = h_TOF_to_E->GetXaxis()->FindBin(tof);
    if (xb <= 1 || xb > h_TOF_to_E->GetNbinsX())
        return -998.;

    if (!isGoods[xb - 1])
        return -998.;
    else {
        return h_TOF_to_E_pxs[xb - 1]->GetRandom();
    }
}

Double_t getTOFToy(Double_t ene) { // [MeV]
    Int_t yb = h_TOF_to_E->GetYaxis()->FindBin(ene);
    if (yb <= 1 || yb > h_TOF_to_E->GetNbinsY())
        return -998.;

    if (!isGoodsy[yb - 1])
        return -998.;
    else {
        return h_TOF_to_E_pys[yb - 1]->GetRandom();
    }
}

// const Double_t flightPath = 64.11;    // [m]
// const Double_t deltaT = 0.325110;     // [us]
const Double_t flightPath = 63.8;    // [m]
const Double_t deltaT = 0.42;        // [us]
const Double_t MNN = 939.5654133;    // MeV/c2 from: https://physics.nist.gov/cgi-bin/cuu/Value?mn|search_for=neutron+mass
Double_t getEnergy0(Double_t mtof) { // ns
    Double_t tof = g_TOF_Corrections->Eval(mtof);
    tof /= 1.E+3;                     // us
    Double_t CC = TMath::C() / 1.E+6; // m / us
    Double_t beta = flightPath / (tof + deltaT) / CC;
    Double_t gamma = TMath::Sqrt(1. / (1. - beta * beta));

    return MNN * (gamma - 1.);
}

Double_t getTOF00(Double_t ene) {      // MeV
    Double_t CC = TMath::C() / 1.E+6; // m / us
    Double_t delta = TMath::Sqrt(1. - 1. / (ene / MNN + 1) / (ene / MNN + 1));
    Double_t tof = flightPath / CC * 1. / delta - deltaT; // us
    tof *= 1.E+3;                                         // ns

    return g_TOF_Corrections_invert->Eval(tof);
}

struct ARTIERECO_holder {
    TString type;
    Double_t Qbeam;
    Double_t duration;
    Double_t T0s;
    TH1D *h_TOF;
    TH1D *h_TOF_log;
    TH1D *h_E;
    TH1D *h_E_log;
};

TGraphAsymmErrors *rebinXsec(TGraphAsymmErrors *g, Int_t rebin_factor) {
    Int_t n = g->GetN();
    Double_t *x = g->GetX();
    Double_t *exl = g->GetEXlow();
    Double_t *exh = g->GetEXhigh();
    Double_t *y = g->GetY();
    Double_t *eyl = g->GetEYlow();
    Double_t *eyh = g->GetEYhigh();

    Double_t ave_x = 0., ave_y = 0., ave_exl = 0., ave_exh = 0., ave_eyl = 0., ave_eyh = 0.;
    vector<Double_t> _ave_x, _ave_y, _ave_exl, _ave_exh, _ave_eyl, _ave_eyh;
    for (Int_t i = 0; i < n; ++i) {
        ave_x += x[i];
        ave_y += y[i];
        ave_exl += exl[i] * exl[i];
        ave_exh += exh[i] * exh[i];
        ave_eyl += eyl[i] * eyl[i];
        ave_eyh += eyh[i] * eyh[i];

        if ((i + 1) % rebin_factor == 0) {
            ave_x /= rebin_factor;
            _ave_x.push_back(ave_x);

            ave_y /= rebin_factor;
            _ave_y.push_back(ave_y);

            ave_exl = TMath::Sqrt(ave_exl);
            ave_exl /= rebin_factor;
            _ave_exl.push_back(ave_exl);

            ave_exh = TMath::Sqrt(ave_exh);
            ave_exh /= rebin_factor;
            _ave_exh.push_back(ave_exh);

            ave_eyl = TMath::Sqrt(ave_eyl);
            ave_eyl /= rebin_factor;
            _ave_eyl.push_back(ave_eyl);

            ave_eyh = TMath::Sqrt(ave_eyh);
            ave_eyh /= rebin_factor;
            _ave_eyh.push_back(ave_eyh);

            ave_x = 0.;
            ave_y = 0.;
            ave_exl = 0.;
            ave_exh = 0.;
            ave_eyl = 0.;
            ave_eyh = 0.;
        }
    }

    TGraphAsymmErrors *g_rebin = new TGraphAsymmErrors(_ave_x.size(), &_ave_x[0], &_ave_y[0], &_ave_exl[0], &_ave_exh[0], &_ave_eyl[0], &_ave_eyh[0]);
    g_rebin->SetName((TString)g->GetName() + Form("_rebin_%d", rebin_factor));
    g_rebin->SetTitle(g->GetTitle());

    return g_rebin;
}
