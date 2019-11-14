/*
   Waveform
   Usage:
   $ root -b -q ARTIE_Look.C(+)

   To run in compiled mode, use the "+".

 */

#include "AtlasStyle.C"

#include <iostream>
#include <fstream>
#include <vector>

#include "TROOT.h"
#include "TStopwatch.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TMultiGraph.h"

using namespace std;

//------------------------------------------------------------------------------
// Main method
void ARTIE_Look(Int_t run) {
        // Prevent canvases from being drawn.
        gROOT->SetBatch(kTRUE);
        gROOT->Reset();

        SetAtlasStyle();

        TStopwatch* clock = new TStopwatch();
        clock->Start();

        TFile* fin = new TFile(Form("../../data-wfm/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", run));
        TTree* artie = (TTree*) fin->Get("artie");
        // variables
        Int_t det_flag; // 2->det 2, 3->det 3, 23-> coincidence between det 2 and 3
        // Detector 2 info
        Double_t islow2;
        Double_t ifast2;
        Double_t tof2;
        std::vector<uint16_t> *wfm2 = 0;
        // Detector 3 info
        Double_t islow3;
        Double_t ifast3;
        Double_t tof3;
        std::vector<uint16_t> *wfm3 = 0;

        // scaler info
        Double_t scaler_timestamp;
        Double_t t0s;
        Double_t Qbeam;
        Double_t clic;
        artie->SetBranchStatus("*",0); // disable all branches
        artie->SetBranchStatus("det_flag",1); // e.g. activate branch det_flag
        artie->SetBranchAddress("det_flag",&det_flag);

        artie->SetBranchStatus("islow2",1);
        artie->SetBranchAddress("islow2",&islow2);
        artie->SetBranchStatus("ifast2",1);
        artie->SetBranchAddress("ifast2",&ifast2);
        artie->SetBranchStatus("tof2",1);
        artie->SetBranchAddress("tof2",&tof2);
        artie->SetBranchStatus("wfm2",1);
        artie->SetBranchAddress("wfm2",&wfm2);

        artie->SetBranchStatus("islow3",1);
        artie->SetBranchAddress("islow3",&islow3);
        artie->SetBranchStatus("ifast3",1);
        artie->SetBranchAddress("ifast3",&ifast3);
        artie->SetBranchStatus("tof3",1);
        artie->SetBranchAddress("tof3",&tof3);
        artie->SetBranchStatus("wfm3",1);
        artie->SetBranchAddress("wfm3",&wfm3);

        artie->SetBranchStatus("scaler_timestamp",1);
        artie->SetBranchAddress("scaler_timestamp",&scaler_timestamp);
        artie->SetBranchStatus("t0s",1);
        artie->SetBranchAddress("t0s",&t0s);
        artie->SetBranchStatus("Qbeam",1);
        artie->SetBranchAddress("Qbeam",&Qbeam);
        artie->SetBranchStatus("clic",1);
        artie->SetBranchAddress("clic",&clic);

        // 1- scaler histogram to define which sections of the run to analize
        // scaler read every 60s
        Double_t DeltaT = 5.*3600;
        Int_t nDeltaT = (Int_t) DeltaT / 60.;
        TH1D* h_scaler = new TH1D("h_scaler","; timestamp (s); a.u.", nDeltaT, 0., DeltaT);
        artie->Draw("scaler_timestamp>>h_scaler");
        TCanvas* c_scaler = new TCanvas("c_scaler","");
        c_scaler->cd();
        h_scaler->Draw("HIST");
        gPad->RedrawAxis();
        c_scaler->Update();
        c_scaler->SaveAs(Form("scaler_R%d.pdf", run));
        c_scaler->SaveAs(Form("scaler_R%d.root", run));

        // global run info
        TH1D* h_t0s = new TH1D("h_t0s","; timestamp (s); t0s", nDeltaT, 0., DeltaT);
        TH1D* h_Qbeam = new TH1D("h_Qbeam","; timestamp (s); Q_{beam} (a.u.)", nDeltaT, 0., DeltaT);
        TH1D* h_clic = new TH1D("h_clic","; timestamp (s); CLIC", nDeltaT, 0., DeltaT);

        Double_t t0s_tot = 0., Qbeam_tot = 0., clic_tot = 0.;
        Double_t t0s_temp = 0, Qbeam_temp = 0., clic_temp = 0.;
        Double_t previous_timestamp = 0.;
        Long64_t nentries = artie->GetEntries();
        Long64_t nbytes = 0;
        for (Long64_t i=0; i<nentries; ++i) {
                nbytes += artie->GetEntry(i);
                if (i==0) {
                        previous_timestamp = scaler_timestamp;
                        t0s_temp = t0s;
                        Qbeam_temp = Qbeam;
                        clic_temp = clic;
                }

                if (scaler_timestamp > previous_timestamp) {
                        Int_t bin = h_scaler->FindBin(scaler_timestamp);
                        if (bin == h_scaler->GetNbinsX()) continue;

                        h_t0s->SetBinContent(bin-1, t0s); t0s_tot += t0s;
                        h_Qbeam->SetBinContent(bin-1, Qbeam); Qbeam_tot += Qbeam;
                        h_clic->SetBinContent(bin-1, clic); clic_tot += clic;

                        previous_timestamp = scaler_timestamp;
                }

                if (i%2500 == 0 && det_flag == 23) {
                        Int_t nwfm = (Int_t) wfm2->size();
                        std::vector<double> x, y2, y3;
                        for (Int_t e=0; e<nwfm; ++e) {
                                x.push_back(e);
                                y2.push_back(wfm2->at(e));
                                y3.push_back(wfm3->at(e));
                        }
                        TGraph* g2 = new TGraph(nwfm, &x[0], &y2[0]);
                        g2->SetName(Form("g2_%lld", i)); g2->SetLineColor(kRed);
                        TGraph* g3 = new TGraph(nwfm, &x[0], &y3[0]);
                        g3->SetName(Form("g3_%lld", i)); g3->SetLineColor(kBlue);
                        TMultiGraph* mg = new TMultiGraph();
                        mg->SetName(Form("mg_%lld", i));
                        mg->Add(g2,"l");
                        mg->Add(g3,"l");
                        mg->SetTitle("; sample; ADC");
                        mg->Draw("A");
                        mg->GetYaxis()->SetRangeUser(8000,16000);

                        TCanvas* c = new TCanvas("c","");
                        c->cd();
                        mg->Draw("A");
                        gPad->RedrawAxis();
                        c->Update();
                        c->SaveAs(Form("pics/c_%lld.pdf", i));

                }

        }
        cout << "INFO -- TOTAL t0s=" << t0s_tot << " Qbeam=" << Qbeam_tot << " CLIC=" << clic_tot << endl;

        TFile* fout = new TFile(Form("out_R%d.root", run), "RECREATE");
        fout->cd();
        h_scaler->Write();
        h_t0s->Write();
        h_Qbeam->Write();
        h_clic->Write();
        fout->Close();

        cout << "Done! " << clock->RealTime() << " s." << endl;
}
