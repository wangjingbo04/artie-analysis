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

using namespace std;

TH1D *getTENDF(TH1D *h_xsec, Double_t n) {
    TH1D *h_T = (TH1D *)h_xsec->Clone((TString)h_xsec->GetName() + "_T");
    for (Int_t b = 1; b <= h_T->GetNbinsX(); ++b)
        h_T->SetBinContent(b, TMath::Exp(-n * h_xsec->GetBinContent(b)));

    return h_T;
}

Double_t Var_Ya(Double_t Xa, Double_t Sigma, Double_t Delta, Int_t N, Double_t SumX2, Double_t SumX) { return (TMath::Power(Sigma, 2) / Delta) * (SumX2 - 2 * Xa * SumX + N * TMath::Power(Xa, 2)); }

Double_t bkgModel(Double_t *x, Double_t *p) {
    // https://ec.europa.eu/jrc/en/publication/eur-scientific-and-technical-research-reports/neutron-resonance-spectroscopy-characterisation-materials-and-objects
    // return p[0] + p[1] * TMath::Exp(-p[2] * x[0]);
    return p[0];
}

//------------------------------------------------------------------------------
// Main method
void ARTIE_BkgLAr(Int_t rebin_factor = 2) {
    // Prevent canvases from being drawn.
    //gROOT->SetBatch(kTRUE);
    gROOT->Reset();

    SetAtlasStyle();
    SetARTIEParameters();
    SetARTIERecoParameters();
    SetARTIESmearParameters();

    TStopwatch *clock = new TStopwatch();
    clock->Start();

    TFile *fin0 = new TFile("ArgonCrossSection.root", "READ");

    Double_t Qbeam_LAr = ((TH1D *)fin0->Get("qbeam"))->GetBinContent(1);
    Double_t Qbeam_GAr = ((TH1D *)fin0->Get("qbeam"))->GetBinContent(2);
    cout << "QBEAM LAr: " << Qbeam_LAr << '\n';
    cout << "QBEAM GAr: " << Qbeam_GAr << '\n';

    TH1D *h_LAr_TOF_log = (TH1D *)fin0->Get("LAr_tof_linearbin"); // NLAr * QbeamGAr / QbeamLAr
    h_LAr_TOF_log->SetName("h_LAr_TOF_log");
    h_LAr_TOF_log->SetTitle("; TOF (ns); evts. / Q_{beam} (a.u.)");
    h_LAr_TOF_log->Scale(1. / Qbeam_GAr); // NLAr / QbeamLAr

    Int_t __NTOFBins = h_LAr_TOF_log->GetNbinsX();
    cout<<"Number of TOF bins = "<<__NTOFBins<<endl;
    Double_t *__TOFBins = new Double_t[__NTOFBins + 1];
    for (Int_t b = 1; b <= __NTOFBins + 1; ++b)
        __TOFBins[b - 1] = h_LAr_TOF_log->GetBinLowEdge(b);

    TH1D *h_LAr_E_log = (TH1D *)fin0->Get("LAr_energy_logbin");
    h_LAr_E_log->SetName("h_LAr_E_log");
    h_LAr_E_log->SetTitle("; E (eV); evts. / Q_{beam} (a.u.)");
    h_LAr_E_log->Scale(1. / Qbeam_GAr);

    Int_t __NEBins = h_LAr_E_log->GetNbinsX();
    Double_t *__EBins = new Double_t[__NEBins + 1];
    for (Int_t b = 1; b <= __NEBins + 1; ++b)
        __EBins[b - 1] = h_LAr_E_log->GetBinLowEdge(b);

    // build ARGON
    Double_t fAr = 100. / 100.;
    Int_t ArsotopesN = 3;
    vector<Int_t> Arsotopes;
    Arsotopes.push_back(36);
    Arsotopes.push_back(38);
    Arsotopes.push_back(40);
    vector<Double_t> ArsotopesFrac;
    ArsotopesFrac.push_back(0.334 / 100.);
    ArsotopesFrac.push_back(0.063 / 100.);
    ArsotopesFrac.push_back(99.604 / 100.);
    vector<TGraph *> ArsotopesGraph;
    for (Int_t i = 0; i < ArsotopesN; ++i) {
        TGraph *g = new TGraph(Form("../xsecs/Nat_Ar/Ar%d_xsec_ENDF.txt", Arsotopes[i]));
        g->SetName(Form("gArsotopes_Ar%d", Arsotopes[i]));
        ArsotopesGraph.push_back(g);
    }
    setUpXsecParameters(ArsotopesN, ArsotopesFrac, ArsotopesGraph);

    TH1D *hAr_E_ENDF = new TH1D("hAr_E_ENDF", "; E (eV); #sigma (b)", __NEBins, __EBins);
    for (Int_t b = 1; b <= h_LAr_E_log->GetNbinsX(); ++b)
        hAr_E_ENDF->SetBinContent(b, getXsec(1.E-6 * hAr_E_ENDF->GetXaxis()->GetBinCenterLog(b)));
    hAr_E_ENDF->SetLineColor(kBlue);

    Double_t d = 168.;    // [cm]
    Double_t rho = 1.318; // [g/cm3] from T. Erjavec and Y. Bezawada
    Double_t saAr = 39.948 * fAr;
    Double_t n = d * rho * TMath::Na() * 1.E-24 / saAr;
    cout << "n = " << n << "atm / b" << '\n';

    TH1D *hAr_E_ENDF_T = getTENDF(hAr_E_ENDF, n);
    hAr_E_ENDF_T->SetTitle("; E (eV); T");

    map<Double_t, Double_t> m_TOF_ENDF_T;
    for (Int_t b = 1; b <= hAr_E_ENDF_T->GetNbinsX(); ++b) {
        Double_t ene = 1.E-6 * hAr_E_ENDF_T->GetXaxis()->GetBinCenterLog(b);
        Double_t T = hAr_E_ENDF_T->GetBinContent(b);
        Double_t tofm = getTOF00(ene);
        m_TOF_ENDF_T[tofm] = T;
    }
    vector<Double_t> x, y;
    for (auto &m : m_TOF_ENDF_T) {
        x.push_back(m.first);
        y.push_back(m.second);
    }
    TGraph *gTOF_ENDF_T = new TGraph(x.size(), &x[0], &y[0]);
    gTOF_ENDF_T->SetName("gTOF_ENDF_T");
    gTOF_ENDF_T->SetTitle("LAr; TOF (ns); T");

    gTOF_ENDF_T->GetXaxis()->SetLimits(7.5E+2, 2.E+5);

    TCanvas *cc = new TCanvas("cc", "");
    cc->cd();
    cc->SetLogx();
    cc->SetLogy();
    gTOF_ENDF_T->Draw("AL");
    gPad->RedrawAxis();
    cc->Update();
    cc->SaveAs("ARTIE_LAr_T.pdf");

    TH1D *h_LAr_TOF_log_bkg = (TH1D *)h_LAr_TOF_log->Clone("h_LAr_TOF_log_bkg");
    h_LAr_TOF_log_bkg->Reset("MICES");
    TH1D *h_LAr_TOF_log_bkg_v0 = (TH1D *)h_LAr_TOF_log->Clone("h_LAr_TOF_log_bkg_v0");
    h_LAr_TOF_log_bkg_v0->Reset("MICES");
    // h_LAr_TOF_log_bkg->Rebin(2);
    for (Int_t b = 1; b <= h_LAr_TOF_log_bkg->GetNbinsX(); ++b) {
        Double_t tof = h_LAr_TOF_log_bkg->GetXaxis()->GetBinCenterLog(b);
        Int_t bb = h_LAr_TOF_log->FindBin(tof);
        Double_t T = gTOF_ENDF_T->Eval(tof);
        if (T < 1.E-6 && tof > 1.0E+4) {
            cout << b << '\t' << tof << '\t' << T << '\n';

            h_LAr_TOF_log_bkg->SetBinContent(b, h_LAr_TOF_log->GetBinContent(bb));
            h_LAr_TOF_log_bkg->SetBinError(b, h_LAr_TOF_log->GetBinError(bb));
        }
        if (T < 1.E-6 && tof > 1.2E+3 && tof < 1.E+4) {
            h_LAr_TOF_log_bkg_v0->SetBinContent(b, h_LAr_TOF_log->GetBinContent(bb));
            h_LAr_TOF_log_bkg_v0->SetBinError(b, h_LAr_TOF_log->GetBinError(bb));
        }
    }

    // TF1 *f_bkg_TOF = new TF1("f_bkg_TOF", bkgModel, h_LAr_TOF_log_bkg->GetBinLowEdge(1), h_LAr_TOF_log_bkg->GetBinLowEdge(h_LAr_TOF_log_bkg->GetNbinsX() + 1), 6);
    // TF1 *f_bkg_TOF = new TF1("f_bkg_TOF", bkgModel, h_LAr_TOF_log_bkg->GetBinLowEdge(1), h_LAr_TOF_log_bkg->GetBinLowEdge(h_LAr_TOF_log_bkg->GetNbinsX() + 1), 3);
    TF1 *f_bkg_TOF = new TF1("f_bkg_TOF", bkgModel, h_LAr_TOF_log_bkg->GetBinLowEdge(1), h_LAr_TOF_log_bkg->GetBinLowEdge(h_LAr_TOF_log_bkg->GetNbinsX() + 1), 1);
    f_bkg_TOF->SetParName(0, "b_{0}");
    f_bkg_TOF->SetParameter(0, 1.E-10);
    
    /*
    f_bkg_TOF->SetParLimits(0, 0., 5. * h_LAr_TOF_log_bkg->GetMaximum());
    f_bkg_TOF->SetParName(1, "b_{1}");
    f_bkg_TOF->SetParameter(1, 1.E-8);
    f_bkg_TOF->SetParLimits(1, 0., 5. * h_LAr_TOF_log_bkg->GetMaximum());
    f_bkg_TOF->SetParName(2, "#lambda_{1}");
    f_bkg_TOF->SetParameter(2, 1.E-3);
    f_bkg_TOF->SetParLimits(2, 1.E-9, 1.);
    */
    /*
    f_bkg_TOF->SetParName(3, "b_{2}");
    f_bkg_TOF->SetParameter(3, 100.);
    f_bkg_TOF->SetParLimits(3, 0., 50. * h_LAr_TOF_log_bkg->GetMaximum());
    f_bkg_TOF->SetParName(4, "#lambda_{2}");
    f_bkg_TOF->SetParameter(4, 1.E-6);
    f_bkg_TOF->SetParLimits(4, 1.E-15, 1.);
    f_bkg_TOF->SetParName(5, "t_{0}");
    f_bkg_TOF->SetParameter(5, -1.E+3);
    f_bkg_TOF->SetParLimits(5, -5.E+4, 0.);
    */
    f_bkg_TOF->SetLineColor(kRed);
    f_bkg_TOF->SetNpx(1000);

    cout << h_LAr_TOF_log_bkg->Integral() << '\n';
    for (Int_t t = 0; t < 100; ++t)
        h_LAr_TOF_log_bkg->Fit("f_bkg_TOF", "Q0");
    h_LAr_TOF_log_bkg->Fit("f_bkg_TOF", "R0");

    // confidence intervals
    TGraphErrors *grint = new TGraphErrors(h_LAr_TOF_log_bkg->GetNbinsX());
    grint->SetName("grint");
    for (Int_t b = 1; b <= h_LAr_TOF_log_bkg->GetNbinsX(); ++b) {
        Double_t tof = h_LAr_TOF_log_bkg->GetXaxis()->GetBinCenterLog(b);
        grint->SetPoint(b - 1, tof, 0);
    }
    (TVirtualFitter::GetFitter())->GetConfidenceIntervals(grint, 0.90); // C.L.=0.95
    //(TVirtualFitter::GetFitter())->GetConfidenceIntervals(grint, 0.999); // C.L.=0.95
    grint->SetLineWidth(2);

    vector<Double_t> x_conf_int, y_up_conf_int, y_low_conf_int;
    for (Int_t b = 1; b <= h_LAr_TOF_log_bkg->GetNbinsX(); ++b) {
        x_conf_int.push_back(grint->GetX()[b - 1]);
        Double_t val = grint->GetY()[b - 1], val_er = grint->GetEY()[b - 1];
        Double_t val_up = val + val_er;
        y_up_conf_int.push_back(val_up);
        Double_t val_low = val - val_er;
        if (val_low < 0.)
            val_low = 0.;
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

    h_LAr_TOF_log_bkg->SetMarkerStyle(kFullCircle);
    h_LAr_TOF_log_bkg_v0->SetMarkerStyle(kOpenCircle);

    h_LAr_TOF_log->SetLineColor(kGray);

    TH1D *h_LAr_TOF_log_bkg_exp = (TH1D *)h_LAr_TOF_log->Clone("h_LAr_TOF_log_bkg_exp");
    h_LAr_TOF_log_bkg_exp->Reset("MICES");
    h_LAr_TOF_log_bkg_exp->SetLineColor(kRed);
    TH1D *h_LAr_TOF_log_bkg_sub = (TH1D *)h_LAr_TOF_log->Clone("h_LAr_TOF_log_bkg_sub");
    h_LAr_TOF_log_bkg_sub->Reset("MICES");
    h_LAr_TOF_log_bkg_sub->SetLineColor(kBlue);

    Double_t factor = 1.;
    for (Int_t b = 1; b <= h_LAr_TOF_log_bkg_exp->GetNbinsX(); ++b) {
        Double_t tof = h_LAr_TOF_log_bkg_exp->GetXaxis()->GetBinCenterLog(b);
        Double_t val_bkg = f_bkg_TOF->Eval(tof);

        h_LAr_TOF_log_bkg_exp->SetBinContent(b, val_bkg);
        Double_t val = h_LAr_TOF_log->GetBinContent(b) - factor * val_bkg;
        if (val < 0.) {
            h_LAr_TOF_log_bkg_sub->SetBinContent(b, 0.);
        } else {
            h_LAr_TOF_log_bkg_sub->SetBinContent(b, val);
        }
    }

    h_LAr_TOF_log->SetLineColor(kGray);
    h_LAr_TOF_log->GetXaxis()->SetRangeUser(8.E+2, 2.E+5);
    h_LAr_TOF_log->GetYaxis()->SetRangeUser(2.E-10, 2.E-5);

    TCanvas *c = new TCanvas("c", "");
    c->cd();
    c->SetLogx();
    c->SetLogy();
    h_LAr_TOF_log->Draw("HIST");
    h_LAr_TOF_log_bkg->Draw("SAME");
    h_LAr_TOF_log_bkg_v0->Draw("SAME");
    // h_LAr_TOF_log_bkg->Draw("SAME HIST");
    f_bkg_TOF->Draw("SAME L");
    h_LAr_TOF_log_bkg_sub->Draw("SAME HIST");
    grint_up->Draw("SAME L");
    grint_low->Draw("SAME L");
    gPad->RedrawAxis();
    c->Update();
    c->SaveAs("TOF_ARTIE_LAr_bkg.pdf");

    // convert to energy
    TH1D *h_LAr_E_log_bis = (TH1D *)fin0->Get("LAr_energy_logbin");
    h_LAr_E_log_bis->Reset("MICES");
    h_LAr_E_log_bis->SetTitle("; E (eV); evts. / Q_{beam} (a.u.)");

    vector<Double_t> xx_conf_int, yy_conf_int, yy_up_conf_int, yy_low_conf_int, zz_conf_int;
    for (Int_t b = 1; b <= h_LAr_TOF_log->GetNbinsX(); ++b) {
        Double_t tof = h_LAr_TOF_log->GetXaxis()->GetBinCenterLog(b);
        zz_conf_int.push_back(tof);
        Double_t val = h_LAr_TOF_log->GetBinContent(b);
        Double_t ene = 1.E+6 * getEnergy0(tof);
        xx_conf_int.push_back(ene);

        h_LAr_E_log_bis->Fill(ene, val);

        Double_t bkg = f_bkg_TOF->Eval(tof);
        yy_conf_int.push_back(bkg);
        Double_t bkg_up = grint_up->Eval(tof);
        yy_up_conf_int.push_back(bkg_up);
        Double_t bkg_low = grint_low->Eval(tof);
        yy_low_conf_int.push_back(bkg_low);
    }
    cout<<"+++++++++++++++++ Npx ++++++++++++++++ "<<zz_conf_int.size()<<endl;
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
    for (Int_t b = 1; b <= h_LAr_E_log_bis->GetNbinsX(); ++b) {
        Double_t ene = h_LAr_E_log_bis->GetXaxis()->GetBinCenterLog(b);
        Double_t val = grint_E->Eval(ene);
        Double_t val_up = grint_E_up->Eval(ene);
        Double_t val_low = grint_E_low->Eval(ene);
        Double_t width = h_LAr_E_log_bis->GetXaxis()->GetBinWidth(b);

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

    h_LAr_E_log_bis->Rebin(rebin_factor);
    h_LAr_E_log_bis->Scale(1. / rebin_factor);

    h_LAr_E_log_bis->GetYaxis()->SetRangeUser(2.E-10, 2.E-3);

    TCanvas *ccc = new TCanvas("cc", "");
    ccc->cd();
    ccc->SetLogx();
    ccc->SetLogy();
    h_LAr_E_log_bis->Draw("HIST");
    grint_E->Draw("SAME L");
    grint_E_low->Draw("SAME L");
    grint_E_up->Draw("SAME L");
    gPad->RedrawAxis();
    ccc->Update();
    ccc->SaveAs("E_ARTIE_LAr_bkg.pdf");

    TFile *fout = new TFile("ARTIE_Background_LAr.root", "RECREATE");
    fout->cd();
    h_LAr_TOF_log->Write();
    h_LAr_TOF_log_bkg->Write();
    h_LAr_TOF_log_bkg_v0->Write();
    grint_TOF->Write();
    grint_TOF_up->Write();
    grint_TOF_low->Write();
    h_LAr_E_log_bis->Write();
    fout->Close();

    cout << "Done! " << clock->RealTime() << " s." << endl;
}
