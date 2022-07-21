#include "ARTIE_SmearParameters.h"

TH2D *h_map_TOF_to_E;
vector<TH1D *> h_map_TOF_to_E_pys;
vector<Bool_t> map_isGoods;
void SetARTIESmearParameters() {
    std::cout << "Applying ARTIE SMEAR parameters settings ..." << std::endl;
    TFile *fConversionMap = new TFile("../parameters/map_calib.root", "READ");
    h_map_TOF_to_E = (TH2D *)fConversionMap->Get("h_map_TOF_to_E");
    for (Int_t b = 1; b <= h_map_TOF_to_E->GetNbinsY(); ++b) {
        TH1D *h_TOF_to_E_py = (TH1D *)h_map_TOF_to_E->ProjectionX(Form("h_TOF_to_E_py_%d", b - 1), b, b);
        h_map_TOF_to_E_pys.push_back(h_TOF_to_E_py);
        Bool_t isGood = h_TOF_to_E_py->Integral() > 0.;
        map_isGoods.push_back(isGood);
    }
}

Double_t getTOF1(Double_t ene) { // [MeV]
    Int_t yb = h_map_TOF_to_E->GetYaxis()->FindBin(ene);
    if (yb <= 1 || yb > h_map_TOF_to_E->GetNbinsY())
        return -998.;

    if (!map_isGoods[yb - 1])
        return -998.;
    else {
        return h_map_TOF_to_E_pys[yb - 1]->GetRandom();
    }
}

const Double_t __flightPath = 63.8;   // [m]
const Double_t __deltaT = 0.42;       // [us]
const Double_t __MNN = 939.5654133;   // MeV/c2 from: https://physics.nist.gov/cgi-bin/cuu/Value?mn|search_for=neutron+mass
Double_t getEnergy00(Double_t tof) {  // ns
    tof /= 1.E+3;                     // us
    Double_t CC = TMath::C() / 1.E+6; // m / us
    Double_t beta = __flightPath / (tof + __deltaT) / CC;
    Double_t gamma = TMath::Sqrt(1. / (1. - beta * beta));

    return __MNN * (gamma - 1.);
}

const Int_t ntrials = 5000;
TH1D *getXSecSmeared(TH1D *hxsec) {
    TH1D *hxsec_smeared = (TH1D *)hxsec->Clone((TString)hxsec->GetName() + "_smeared");
    hxsec_smeared->Reset("MICES");
    hxsec_smeared->SetLineColor(kRed);

    for (Int_t b = 1; b <= hxsec->GetNbinsX(); ++b) {
        Double_t ene = hxsec->GetXaxis()->GetBinCenterLog(b);
        Double_t xsec = hxsec->GetBinContent(b);

        for (Int_t t = 0; t < ntrials; ++t) {
            Double_t tof = getTOF1(ene);
            if (tof < 0)
                continue;
            Double_t ene0 = getEnergy00(tof);
            hxsec_smeared->Fill(ene0, xsec);
        }
    }
    hxsec_smeared->Scale(1. / ntrials);

    return hxsec_smeared;
}
