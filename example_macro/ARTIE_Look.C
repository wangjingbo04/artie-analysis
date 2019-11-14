/*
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
#include "TGaxis.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TMultiGraph.h"

using namespace std;

Bool_t CX_inTimeRange(Double_t t, Double_t tmin, Double_t tmax) {
        return (t>=tmin && t<tmax);
}

Double_t getTotInRange(TH1D* h, Double_t min, Double_t max) {
        return (h->GetBinContent(h->FindBin(max)) - h->GetBinContent(h->FindBin(min)));
}

//------------------------------------------------------------------------------
// Main method
void ARTIE_Look(Int_t run) {
        // Prevent canvases from being drawn.
        gROOT->SetBatch(kTRUE);
        gROOT->Reset();

        SetAtlasStyle();

        TStopwatch* clock = new TStopwatch();
        clock->Start();

        TFile* fin = new TFile(Form("../../data/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", run));
        TTree* artie = (TTree*) fin->Get("artie");
        // variables
        Int_t det_flag; // 2->det 2, 3->det 3, 23-> coincidence between det 2 and 3
        // Detector 2 info
        Double_t islow2;
        Double_t ifast2;
        Double_t tof2;
        // Detector 3 info
        Double_t islow3;
        Double_t ifast3;
        Double_t tof3;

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

        artie->SetBranchStatus("islow3",1);
        artie->SetBranchAddress("islow3",&islow3);
        artie->SetBranchStatus("ifast3",1);
        artie->SetBranchAddress("ifast3",&ifast3);
        artie->SetBranchStatus("tof3",1);
        artie->SetBranchAddress("tof3",&tof3);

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

                h_scaler->Fill(scaler_timestamp);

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

        }
        // cumulative distributions
        TH1D* h_scaler_cm = (TH1D*) h_scaler->GetCumulative(); h_scaler_cm->SetLineColor(kRed);
        TH1D* h_t0s_cm = (TH1D*) h_t0s->GetCumulative(); h_t0s_cm->SetLineColor(kRed);
        TH1D* h_Qbeam_cm = (TH1D*) h_Qbeam->GetCumulative(); h_Qbeam_cm->SetLineColor(kRed);
        TH1D* h_clic_cm = (TH1D*) h_clic->GetCumulative(); h_clic_cm->SetLineColor(kRed);

        TCanvas* c_scaler = new TCanvas("c_scaler","");
        c_scaler->cd();
        c_scaler->Divide(1,2);
        c_scaler->cd(1);
        h_scaler->Draw("HIST");
        c_scaler->cd(2);
        h_scaler_cm->Draw("HIST");
        gPad->RedrawAxis();
        c_scaler->Update();
        c_scaler->SaveAs(Form("c_scaler_%d.pdf", run));
        c_scaler->SaveAs(Form("c_scaler_%d.root", run));

        TCanvas* c_t0s = new TCanvas("c_t0s","");
        c_t0s->cd();
        c_t0s->Divide(1,2);
        c_t0s->cd(1);
        h_t0s->Draw("HIST");
        c_t0s->cd(2);
        h_t0s_cm->Draw("HIST");
        gPad->RedrawAxis();
        c_t0s->Update();
        c_t0s->SaveAs(Form("c_t0s_%d.pdf", run));
        c_t0s->SaveAs(Form("c_t0s_%d.root", run));

        TCanvas* c_Qbeam = new TCanvas("c_Qbeam","");
        c_Qbeam->cd();
        c_Qbeam->Divide(1,2);
        c_Qbeam->cd(1);
        h_Qbeam->Draw("HIST");
        c_Qbeam->cd(2);
        h_Qbeam_cm->Draw("HIST");
        gPad->RedrawAxis();
        c_Qbeam->Update();
        c_Qbeam->SaveAs(Form("c_Qbeam_%d.pdf", run));
        c_Qbeam->SaveAs(Form("c_Qbeam_%d.root", run));

        TCanvas* c_check = new TCanvas("c_check","");
        c_check->cd();
        c_check->Divide(2,2);
        c_check->cd(1);
        h_scaler->Draw("HIST");
        c_check->cd(2);
        h_t0s->Draw("HIST");
        c_check->cd(3);
        h_Qbeam->Draw("HIST");
        c_check->cd(4);
        gPad->RedrawAxis();
        c_check->Update();
        c_check->SaveAs(Form("c_check_%d.pdf", run));
        c_check->SaveAs(Form("c_check_%d.root", run));

        // 2- select regions by looking at check histograms
        // e.g. define 2 regions
        Double_t r0_min = 5000., r0_max = 7000.; // R0
        Double_t Qbeam_tot_r0 = getTotInRange(h_Qbeam, r0_min, r0_max);
        Double_t r1_min = 9750., r1_max = 10250.; // R1
        Double_t Qbeam_tot_r1 = getTotInRange(h_Qbeam, r1_min, r1_max);
        Double_t Qbeam_tot_cx = Qbeam_tot_r0 + Qbeam_tot_r1;

        TH1D* h_TOF2 = new TH1D("h_TOF2","; TOF; evts.", 10000, 1.E+3, 1.E+7); h_TOF2->SetLineColor(kRed);
        TH1D* h_TOF3 = new TH1D("h_TOF3","; TOF; evts.", 10000, 1.E+3, 1.E+7); h_TOF3->SetLineColor(kBlue);

        for (Long64_t i=0; i<nentries; ++i) {
                nbytes += artie->GetEntry(i);

                if (!(CX_inTimeRange(scaler_timestamp, r0_min, r0_max) || CX_inTimeRange(scaler_timestamp, r1_min, r1_max))) continue; // select events only in R0 or R1
                if (det_flag != 23) continue; // select only events with coincidence in det 2 and 3

                h_TOF2->Fill(tof2);
                h_TOF3->Fill(tof3);
        }

        TCanvas* c_tof = new TCanvas("c_tof","");
        c_tof->cd();
        c_tof->SetLogx();
        c_tof->SetLogy();
        h_TOF2->Draw("HIST");
        h_TOF3->Draw("SAME HIST");
        gPad->RedrawAxis();
        c_tof->Update();
        c_tof->SaveAs(Form("c_tof_%d.pdf", run));
        c_tof->SaveAs(Form("c_tof_%d.root", run));

        TFile* fout = new TFile(Form("out_R%d.root", run), "RECREATE");
        fout->cd();
        h_scaler->Write();
        h_scaler_cm->Write();
        h_t0s->Write();
        h_t0s_cm->Write();
        h_Qbeam->Write();
        h_Qbeam_cm->Write();
        h_clic->Write();
        h_clic_cm->Write();
        fout->Close();

        cout << "Done! " << clock->RealTime() << " s." << endl;
}
