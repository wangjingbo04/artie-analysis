/*
  Author: L.Pagani
  Code: analyze al run

  Usage:
  $ root -b -q ARTIE_BkgAl6061.C(+)
*/

#include "../parameters/ARTIE_Parameters.C"
#include "../parameters/ARTIE_RecoParameters.C"
#include "../parameters/ARTIE_SmearParameters.C"
#include "../parameters/AtlasStyle.C"

#include <fstream>
#include <iostream>
#include <vector>

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGaxis.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TH1.h"
#include "TH2.h"
#include "TLegend.h"
#include "TMath.h"
#include "TMultiGraph.h"
#include "TROOT.h"
#include "TSpectrum.h"
#include "TStopwatch.h"
#include "TTree.h"
#include "TVirtualFitter.h"
#include "TMinuit.h"

using namespace std;

vector<Double_t> vec_t;
Double_t tof1 = 15280., tof2 = 23857.;
TGraph *gTOF_ENDF_T;
TH1D *h_GAr_TOF_log;
TH1D *h_Al_TOF_log;
TGraph *gTOF_Exp_T;


TH1D *getTENDF(TH1D *h_xsec, Double_t n) {
    TH1D *h_T = (TH1D *)h_xsec->Clone((TString)h_xsec->GetName() + "_T");
    for (Int_t b = 1; b <= h_T->GetNbinsX(); ++b)
        h_T->SetBinContent(b, TMath::Exp(-n * h_xsec->GetBinContent(b)));

    return h_T;
}

Double_t Var_Ya(Double_t Xa, Double_t Sigma, Double_t Delta, Int_t N, Double_t SumX2, Double_t SumX) { return (TMath::Power(Sigma, 2) / Delta) * (SumX2 - 2 * Xa * SumX + N * TMath::Power(Xa, 2)); }

Double_t bkgModel(Double_t *x, Double_t *p) {
    // https://ec.europa.eu/jrc/en/publication/eur-scientific-and-technical-research-reports/neutron-resonance-spectroscopy-characterisation-materials-and-objects
    // return p[0] + p[1] * TMath::Exp(-p[2] * x[0]) + p[3] * TMath::Exp(-p[4] * x[0]) + p[5] * TMath::Exp(-p[6] * (x[0] + p[7]));
    // return p[0] + p[1] * TMath::Exp(-p[2] * x[0]) + p[3] * TMath::Exp(-p[4] * (x[0] + p[5]));
    // return p[0] + p[1] * TMath::Exp(-p[2] * (x[0] + p[3]));
    // return p[0] + p[1] * x[0];
     return p[0];
    //return 0.14e-8 + p[0]*exp(-1.0*p[1]*x[0]);
}

double interplate(double x1, double y1, double x2, double y2, double x) {
	double xvalues[2] = {x1, x2};
	double yvalues[2] = {y1, y2};
	TGraph *gr = new TGraph(2, xvalues, yvalues);
	double y = gr->Eval(x);
	delete gr; gr=0;
	return y;
}

//______________________________________________________________________________
 void fcn(Int_t &npar, Double_t *gin, Double_t &f, Double_t *par, Int_t iflag)
 {
    //Get the two black points
    Int_t bin = h_Al_TOF_log->FindBin(tof1);
    Double_t N1_al	= h_Al_TOF_log->GetBinContent(bin);
    Double_t N1_gar = h_GAr_TOF_log->GetBinContent(bin);
    Double_t T1 = gTOF_ENDF_T->Eval(tof1);
    bin = h_Al_TOF_log->FindBin(tof2);
    Double_t N2_al	= h_Al_TOF_log->GetBinContent(bin);
    Double_t N2_gar = h_GAr_TOF_log->GetBinContent(bin);
    Double_t T2 = gTOF_ENDF_T->Eval(tof2);
    
    //calculate chisquare
    Int_t n = vec_t.size();
    Double_t chisq = 0;
    Double_t delta = 0;
    for(int i=0; i<n; i++) {
    	Double_t tof = vec_t.at(i);
    	Int_t b = h_Al_TOF_log->FindBin(tof);
      Double_t N_al	= h_Al_TOF_log->GetBinContent(b);
      Double_t N_gar = h_GAr_TOF_log->GetBinContent(b);
      Double_t B1_gar = (N1_al-T1*N1_gar)/(par[0]-T1);
      Double_t B2_gar = (N2_al-T2*N2_gar)/(par[0]-T2);
      Double_t B_gar = B1_gar + (tof-tof1)*(B2_gar-B1_gar)/(tof2-tof1);
      Double_t T = (N_al - par[0]*B_gar)/(N_gar - B_gar);
      Double_t T_endf = gTOF_ENDF_T->Eval(tof);
      delta = (T-T_endf)*(T-T_endf)/T_endf;
      chisq += delta;
    }
    cout<<"chisq = "<<chisq<<endl;
    f = chisq;
 }

//------------------------------------------------------------------------------
// Main method
void Bkg_minuit(Int_t rebin = 1) {
    // Prevent canvases from being drawn.
    //gROOT->SetBatch(kTRUE);
    gROOT->Reset();

    SetAtlasStyle();
    SetARTIEParameters();
    SetARTIERecoParameters();
    SetARTIESmearParameters();

    TStopwatch *clock = new TStopwatch();
    clock->Start();

    TFile *fin0 = new TFile("AluminiumCrossSection.root", "READ");
    Double_t Qbeam_Al = ((TH1D *)fin0->Get("qbeam"))->GetBinContent(1);
    Double_t Qbeam_GAr = ((TH1D *)fin0->Get("qbeam"))->GetBinContent(2);
    cout << "QBEAM AL: " << Qbeam_Al << '\n';
    cout << "QBEAM GAr: " << Qbeam_GAr << '\n';

    //TH1D *h_Al_TOF_log = (TH1D *)fin0->Get("Alum_tof_linearbin"); // NAl * QbeamGAr / QbeamAl
    h_Al_TOF_log = (TH1D *)fin0->Get("Alum_tof_linearbin"); // NAl * QbeamGAr / QbeamAl
    h_Al_TOF_log->SetName("h_Al_TOF_log");
    h_Al_TOF_log->SetTitle("; TOF (ns); evts. / Q_{beam} (a.u.)");

    //TH1D *h_GAr_TOF_log = (TH1D *)fin0->Get("GAr_tof_linearbin");
    h_GAr_TOF_log = (TH1D *)fin0->Get("GAr_tof_linearbin");
    h_GAr_TOF_log->SetName("h_GAr_TOF_log");
    h_GAr_TOF_log->SetTitle("; TOF (ns); evts. / Q_{beam} (a.u.)");
		h_Al_TOF_log->Rebin(2);
		h_GAr_TOF_log->Rebin(2);

    /*
    TCanvas *c1 = (TCanvas *)fin0->Get("c1");
    TH1D *h_Al_TOF_log = (TH1D *)c1->GetPrimitive("Alum_tof_linearbin");
    h_Al_TOF_log->SetName("h_Al_TOF_log");
    h_Al_TOF_log->SetTitle("; TOF (ns); evts.");
    // h_Al_TOF_log->Rebin(10);
    TH1D *h_GAr_TOF_log = (TH1D *)c1->GetPrimitive("GAr_tof_linearbin");
    h_GAr_TOF_log->SetName("h_GAr_TOF_log");
    h_GAr_TOF_log->SetTitle("; TOF (ns); evts.");
    // h_GAr_TOF_log->Rebin(10);
    */

    Int_t __NTOFBins = h_Al_TOF_log->GetNbinsX();
    Double_t *__TOFBins = new Double_t[__NTOFBins + 1];
    for (Int_t b = 1; b <= __NTOFBins + 1; ++b)
        __TOFBins[b - 1] = h_Al_TOF_log->GetBinLowEdge(b);

    TH1D *h_Al_E_log = (TH1D *)fin0->Get("Alum_energy_logbin");
    h_Al_E_log->SetName("h_Al_E_log");
    h_Al_E_log->SetTitle("; E (eV); evts. / Q_{beam}");
    // h_Al_E_log->Scale(1. / Qbeam_Al);

    TH1D *h_GAr_E_log = (TH1D *)fin0->Get("GAr_energy_logbin");
    h_GAr_E_log->SetName("h_GAr_E_log");
    h_GAr_E_log->SetTitle("; E (eV); evts. / Q_{beam}");
    // h_GAr_E_log->Scale(1. / Qbeam_GAr);

    Int_t __NEBins = h_Al_E_log->GetNbinsX();
    Double_t *__EBins = new Double_t[__NEBins + 1];
    for (Int_t b = 1; b <= __NEBins + 1; ++b)
        __EBins[b - 1] = h_Al_E_log->GetBinLowEdge(b);

    // build AL6061: https://cdn.standards.iteh.ai/samples/51846/761c31144fb049978b6d11ee4c967876/ISO-6361-5-2011.pdf
    // silicon
    Double_t fSi = 0.6 / 100.; // 0.4 - 0.8
    Double_t saSi = 28.085;

    // iron
    Double_t fFe = 0.7 / 100.;
    Double_t saFe = 55.845;

    // copper
    Double_t fCu = 0.275 / 100.; // 0.15 - 0.40
    Double_t saCu = 63.546;

    // manganese
    Double_t fMn = 0.15 / 100.;
    Double_t saMn = 54.938;

    // manganese
    Double_t fMg = 1.0 / 100.; // 0.8 - 1.2
    Double_t saMg = 24.305;

    // chromium
    Double_t fCr = 0.195 / 100.; // 0.04 - 0.35
    Double_t saCr = 51.996;

    // zinc
    Double_t fZn = 0.25 / 100.;
    Double_t saZn = 65.38;

    // titanium
    Double_t fTi = 0.15 / 100.;
    Double_t saTi = 47.867;

    // aluminium
    Double_t fAl = 1. - fSi - fFe - fCu - fMn - fMg - fCr - fZn - fTi;
    Double_t saAl = 26.981;

    TFile *fENDF = new TFile("alum_toyMC_v1.root", "READ");
    TH1D *hAl6061_ENDF = (TH1D *)fENDF->Get("xsec_vs_e_logbin_conv");

    Double_t d = 2. * 0.518 * 2.54; // [cm] - from John
    Double_t rho = 2.70;            // [g/cm3]
    Double_t saAl6061 = fAl * saAl + fSi * saSi + fFe * saFe + fCu * saCu + fMn * saMn + fMg * saMg + fCr * saCr + fZn * saZn + fTi * saTi;
    Double_t n = d * rho * TMath::Na() * 1.E-24 / saAl6061;
    cout << "n = " << n << "atm / b" << '\n';

    TH1D *hAl_E_ENDF_T = getTENDF(hAl6061_ENDF, n);
    hAl_E_ENDF_T->SetTitle("; E (eV); T");
    TH1D *hAl_E_ENDF_T_flipped = (TH1D *)hAl_E_ENDF_T->Clone("hAl_E_ENDF_T_flipped");
    for (Int_t b = 1; b <= hAl_E_ENDF_T_flipped->GetNbinsX(); ++b)
        hAl_E_ENDF_T_flipped->SetBinContent(b, 1. - hAl_E_ENDF_T_flipped->GetBinContent(b));
    TSpectrum *sAl6061_ENDF = new TSpectrum();
    Int_t nfound = sAl6061_ENDF->Search(hAl_E_ENDF_T_flipped, 7, "", 0.5);
    Double_t *xpeaks = sAl6061_ENDF->GetPositionX();
    cout << "TSpectrum NPeaks = " << nfound << '\n';
    for (Int_t p = 0; p < nfound; ++p) {
        Double_t xp = xpeaks[p];
        Double_t yp = hAl_E_ENDF_T->GetBinContent(hAl_E_ENDF_T->GetXaxis()->FindBin(xp));
        cout << p << '\t' << 1.E-3 * xp << '\t' << yp << '\n';
    }
    Double_t ene0 = 1.E-6 * xpeaks[0], ene1 = 1.E-6 * xpeaks[1];
    Double_t tofm0 = getTOF00(ene0), tofm1 = getTOF00(ene1);
    vector<Double_t> bkg_points;
    bkg_points.push_back(tofm0);
    bkg_points.push_back(tofm1);
    

    map<Double_t, Double_t> m_TOF_ENDF_T;
    for (Int_t b = 1; b <= hAl_E_ENDF_T->GetNbinsX(); ++b) {
        Double_t ene = 1.E-6 * hAl_E_ENDF_T->GetXaxis()->GetBinCenterLog(b);
        Double_t T = hAl_E_ENDF_T->GetBinContent(b);
        Double_t tofm = getTOF00(ene);
        m_TOF_ENDF_T[tofm] = T;
        // cout << b << '\t' << 1.E+3 * ene << " keV" << '\t' << tofm << " ns" << '\n';
    }
    vector<Double_t> x, y;
    for (auto &m : m_TOF_ENDF_T) {
        x.push_back(m.first);
        y.push_back(m.second);
    }
    gTOF_ENDF_T = new TGraph(x.size(), &x[0], &y[0]);
    gTOF_ENDF_T->SetName("gTOF_ENDF_T");
    gTOF_ENDF_T->SetTitle("Al; TOF (ns); T");

    TCanvas *cc = new TCanvas("cc", "");
    cc->cd();
    cc->SetLogx();
    cc->SetLogy();
    gTOF_ENDF_T->Draw("AL");
    // f_bkg_TOF->Draw("SAME L");
    gPad->RedrawAxis();
    cc->Update();
    cc->SaveAs("ARTIE_Al_T.pdf");

    Double_t bkg_max = -998., bkg_min = 998.;
    vector<Double_t> bkg_vals, e_bkg_points, e_bkg_vals;
    for (auto &p : bkg_points) {
        Int_t b = h_Al_TOF_log->FindBin(p);
        //Double_t Ni = h_Al_TOF_log->GetBinContent(b) * Qbeam_Al / Qbeam_GAr; // Luca's normalization is wrong
        Double_t Ni = h_Al_TOF_log->GetBinContent(b); // corrected by Jingbo
        Double_t No = h_GAr_TOF_log->GetBinContent(b);
        Double_t T = gTOF_ENDF_T->Eval(p);

        Double_t bkg = (Ni - T * No) / (1. - T);
        Double_t e_bkg = TMath::Sqrt(T * T * No + Ni) / (1. - T);
        Double_t bkg_tot_up = (bkg + e_bkg) / Qbeam_GAr;
        Double_t bkg_tot_low = (bkg - e_bkg) / Qbeam_GAr;

        if (bkg_tot_up > bkg_max)
            bkg_max = bkg_tot_up;
        if (bkg_tot_low < bkg_min)
            bkg_min = bkg_tot_low;

        bkg_vals.push_back(bkg / Qbeam_GAr);
        e_bkg_points.push_back(0.);
        e_bkg_vals.push_back(e_bkg / Qbeam_GAr);

        cout << p << '\t' << bkg << " +- " << e_bkg << '\n';
    }
    
    //------------------Jingbo's 0-thickness correction with Minuit fit
    cout<<"=================================================================="<<endl;
    for(int i=0;i<44;i++) {
      vec_t.push_back(15200 + i*200);	
    }
    tof1 = 15280.;
    tof2 = 23857.;
    TMinuit *gMinuit = new TMinuit(1);  //initialize TMinuit with a maximum of 1 param
    gMinuit->SetFCN(fcn);
    Double_t arglist[10];
    Int_t ierflg = 0;
 
    arglist[0] = 1;
    gMinuit->mnexcm("SET ERR", arglist ,1,ierflg);
    // Set starting values and step sizes for parameters
    gMinuit->mnparm(0, "a1", 0.2, 0.01, 0, 1, ierflg);
    // Now ready for minimization step
    arglist[0] = 500;
    arglist[1] = 1.;
    gMinuit->mnexcm("MIGRAD", arglist ,2,ierflg);
    // Print results
    Double_t amin,edm,errdef;
    Int_t nvpar,nparx,icstat;
    gMinuit->mnstat(amin,edm,errdef,nvpar,nparx,icstat);
    
    Double_t fitbeta, fitbetaErr;
    gMinuit->GetParameter(0,fitbeta,fitbetaErr);
    cout<<"fitted beta = "<<fitbeta<<" +- "<<fitbetaErr<<endl;
    
    cout<<"=================================================================="<<endl;
    //--------------------------------------------------------------------------
    
    TGraphErrors *g_B_TOF_log = new TGraphErrors(bkg_points.size(), &bkg_points[0], &bkg_vals[0], &e_bkg_points[0], &e_bkg_vals[0]);
    g_B_TOF_log->SetName("g_B_TOF_log");
    g_B_TOF_log->SetMarkerStyle(kFullCircle);
    g_B_TOF_log->SetLineWidth(2);
    
    
    

    // scale by Qbeam
    h_GAr_TOF_log->Scale(1. / Qbeam_GAr);

    TF1 *f_bkg_TOF = new TF1("f_bkg_TOF", bkgModel, h_GAr_TOF_log->GetBinLowEdge(1), h_GAr_TOF_log->GetBinLowEdge(h_GAr_TOF_log->GetNbinsX() + 1), 2);
    f_bkg_TOF->SetParName(0, "b_{0}");
    f_bkg_TOF->SetParName(1, "b_{1}");
    f_bkg_TOF->SetLineColor(kRed);
    f_bkg_TOF->SetNpx(1000);

    for (Int_t t = 0; t < 25; ++t)
        g_B_TOF_log->Fit("f_bkg_TOF", "QREM0", "", 0.9 * bkg_points[0], 1.1 * bkg_points[bkg_points.size() - 1]);
    g_B_TOF_log->Fit("f_bkg_TOF", "R0", "", 0.9 * bkg_points[0], 1.1 * bkg_points[bkg_points.size() - 1]);

    // confidence intervals
    TGraphErrors *grint = new TGraphErrors(h_GAr_TOF_log->GetNbinsX());
    grint->SetName("grint");
    for (Int_t b = 1; b <= h_GAr_TOF_log->GetNbinsX(); ++b) {
        Double_t tof = h_GAr_TOF_log->GetXaxis()->GetBinCenterLog(b);
        grint->SetPoint(b - 1, tof, 0);
    }
    (TVirtualFitter::GetFitter())->GetConfidenceIntervals(grint, 0.68); // C.L.=0.95
    grint->SetLineWidth(2);

    vector<Double_t> x_conf_int, y_up_conf_int, y_low_conf_int;
    for (Int_t b = 1; b <= h_GAr_TOF_log->GetNbinsX(); ++b) {
        x_conf_int.push_back(grint->GetX()[b - 1]);
        Double_t val = grint->GetY()[b - 1], val_er = grint->GetEY()[b - 1];
        Double_t val_up = val + val_er;
        Double_t val_low = val - val_er;
//        if (val_low < 0.)
//            val_low = 0.;
//
//        if (val_up < bkg_max)
//            val_up = bkg_max;
//        if (val_low > bkg_min)
//            val_low = bkg_min;

        y_up_conf_int.push_back(val_up);
        y_low_conf_int.push_back(val_low);
    }
    TGraph *grint_up = new TGraph(x_conf_int.size(), &x_conf_int[0], &y_up_conf_int[0]);
    grint_up->SetName("grint_up");
    grint_up->SetLineColor(kRed);
    grint_up->SetLineStyle(2);
    grint_up->SetLineWidth(1);

    TGraph *grint_low = new TGraph(x_conf_int.size(), &x_conf_int[0], &y_low_conf_int[0]);
    grint_low->SetName("grint_low");
    grint_low->SetLineColor(kRed);
    grint_low->SetLineStyle(2);
    grint_low->SetLineWidth(1);

    TH1D *h_GAr_TOF_log_bkg_sub = (TH1D *)h_GAr_TOF_log->Clone("h_GAr_TOF_log_bkg_sub");
    h_GAr_TOF_log_bkg_sub->Reset("MICES");
    h_GAr_TOF_log_bkg_sub->SetLineColor(kBlue);

    Double_t factor = 1.;
    for (Int_t b = 1; b <= h_GAr_TOF_log_bkg_sub->GetNbinsX(); ++b) {
        Double_t tof = h_GAr_TOF_log_bkg_sub->GetXaxis()->GetBinCenterLog(b);
        Double_t val_bkg = f_bkg_TOF->Eval(tof);
        if (val_bkg < 0.)
            val_bkg = 0.;

        Double_t val = h_GAr_TOF_log->GetBinContent(b) - factor * val_bkg;

        h_GAr_TOF_log_bkg_sub->SetBinContent(b, val);
    }
    h_GAr_TOF_log->SetLineColor(kGray);
    h_GAr_TOF_log->GetXaxis()->SetRangeUser(8.E+2, 2.E+5);
    h_GAr_TOF_log->GetYaxis()->SetRangeUser(2.E-10, 2.E-5);

    TCanvas *c = new TCanvas("c", "");
    c->cd();
    c->SetLogx();
    c->SetLogy();
    h_GAr_TOF_log->Draw("HIST");
    h_GAr_TOF_log_bkg_sub->Draw("HIST SAME");
    g_B_TOF_log->Draw("SAME P");
    f_bkg_TOF->Draw("SAME L");
    grint_up->Draw("SAME L");
    grint_low->Draw("SAME L");
    gPad->RedrawAxis();
    c->Update();
    c->SaveAs("TOF_ARTIE_Al_bkg.pdf");
    c->SaveAs("TOF_ARTIE_Al_bkg.root");

    // convert to energy
    TH1D *h_GAr_E_log_bis = (TH1D *)fin0->Get("GAr_energy_logbin");
    h_GAr_E_log_bis->Reset("MICES");
    h_GAr_E_log_bis->SetTitle("; E (eV); evts. / Q_{beam} (a.u.)");

    vector<Double_t> xx_conf_int, yy_conf_int, yy_up_conf_int, yy_low_conf_int, zz_conf_int;
    for (Int_t b = 1; b <= h_GAr_TOF_log->GetNbinsX(); ++b) {
        Double_t tof = h_GAr_TOF_log->GetXaxis()->GetBinCenterLog(b);
        zz_conf_int.push_back(tof);
        Double_t val = h_GAr_TOF_log->GetBinContent(b);
        Double_t ene = 1.E+6 * getEnergy0(tof);
        xx_conf_int.push_back(ene);

        h_GAr_E_log_bis->Fill(ene, val);

        Double_t bkg = f_bkg_TOF->Eval(tof);
        yy_conf_int.push_back(bkg);
        Double_t bkg_up = grint_up->Eval(tof);
        yy_up_conf_int.push_back(bkg_up);
        Double_t bkg_low = grint_low->Eval(tof);
        yy_low_conf_int.push_back(bkg_low);
    }
    TGraph *grint_TOF = new TGraph(zz_conf_int.size(), &zz_conf_int[0], &yy_conf_int[0]);
    grint_TOF->SetName("grint_TOF");
    grint_TOF->SetLineColor(kRed);
    TGraph *grint_E = new TGraph(xx_conf_int.size(), &xx_conf_int[0], &yy_conf_int[0]);
    grint_E->SetName("grint_E");
    grint_E->SetLineColor(kRed);

    TGraph *grint_TOF_up = new TGraph(zz_conf_int.size(), &zz_conf_int[0], &yy_up_conf_int[0]);
    grint_TOF_up->SetName("grint_TOF_up");
    grint_TOF_up->SetLineColor(kRed);
    grint_TOF_up->SetLineStyle(2);
    TGraph *grint_E_up = new TGraph(zz_conf_int.size(), &xx_conf_int[0], &yy_up_conf_int[0]);
    grint_E_up->SetName("grint_E_up");
    grint_E_up->SetLineColor(kRed);
    grint_E_up->SetLineStyle(2);

    TGraph *grint_TOF_low = new TGraph(zz_conf_int.size(), &zz_conf_int[0], &yy_low_conf_int[0]);
    grint_TOF_low->SetName("grint_TOF_low");
    grint_TOF_low->SetLineColor(kRed);
    grint_TOF_low->SetLineStyle(2);
    TGraph *grint_E_low = new TGraph(xx_conf_int.size(), &xx_conf_int[0], &yy_low_conf_int[0]);
    grint_E_low->SetName("grint_E_low");
    grint_E_low->SetLineColor(kRed);
    grint_E_low->SetLineStyle(2);

    // for Jingbo
    vector<Double_t> jene, jval, jval_up, jval_low;
    for (Int_t b = 1; b <= h_GAr_E_log_bis->GetNbinsX(); ++b) {
        Double_t ene = h_GAr_E_log_bis->GetXaxis()->GetBinCenterLog(b);
        Double_t val = grint_E->Eval(ene);
        Double_t val_up = grint_E_up->Eval(ene);
        Double_t val_low = grint_E_low->Eval(ene);
        Double_t width = h_GAr_E_log_bis->GetXaxis()->GetBinWidth(b);

        jene.push_back(ene);
        jval.push_back(val / width);
        jval_up.push_back(val_up / width);
        jval_low.push_back(val_low / width);
    }
    TGraph *grint_E_j = new TGraph(jene.size(), &jene[0], &jval[0]);
    grint_E_j->SetName("grint_E");
    grint_E_j->SetLineColor(kRed);
    grint_E_j->SetTitle("; E (eV); evts. / Q_{beam} / eV");
    TGraph *grint_E_j_up = new TGraph(jene.size(), &jene[0], &jval_up[0]);
    grint_E_j_up->SetName("grint_E_up");
    grint_E_j_up->SetLineColor(kRed);
    grint_E_j_up->SetLineStyle(kDashed);
    grint_E_j_up->SetTitle("; E (eV); evts. / Q_{beam} / eV");
    TGraph *grint_E_j_low = new TGraph(jene.size(), &jene[0], &jval_low[0]);
    grint_E_j_low->SetName("grint_E_low");
    grint_E_j_low->SetLineColor(kRed);
    grint_E_j_low->SetLineStyle(kDashed);
    grint_E_j_low->SetTitle("; E (eV); evts. / Q_{beam} / eV");

    Int_t rebin_factor = 2;
    h_GAr_E_log_bis->Rebin(rebin_factor);
    h_GAr_E_log_bis->Scale(1. / rebin_factor);

    h_GAr_E_log_bis->GetYaxis()->SetRangeUser(2.E-10, 2.E-3);

    TCanvas *ccccc = new TCanvas("ccccc", "");
    ccccc->cd();
    ccccc->SetLogx();
    ccccc->SetLogy();
    h_GAr_E_log_bis->Draw("HIST");
    grint_E->Draw("SAME L");
    grint_E_low->Draw("SAME L");
    grint_E_up->Draw("SAME L");
    gPad->RedrawAxis();
    ccccc->Update();
    ccccc->SaveAs("E_ARTIE_GAr_bkg.pdf");

    TFile *fout = new TFile("ARTIE_Background_GAr.root", "RECREATE");
    fout->cd();
    h_GAr_TOF_log->Write();
    g_B_TOF_log->Write();
    grint_TOF->Write();
    grint_TOF_up->Write();
    grint_TOF_low->Write();
    h_GAr_E_log_bis->Write();
    fout->Close();

    cout << "Done! " << clock->RealTime() << " s." << endl;
}
