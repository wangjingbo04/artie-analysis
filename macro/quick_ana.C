#include <TFile.h>
#include <TTree.h>
#include <TH1.h>
#include <TF1.h>
#include <TMath.h>
#include <TCanvas.h>
#include <TLeaf.h>
#include <Rtypes.h>
#include <TROOT.h>
#include <TRandom3.h>
#include <TH2.h>
#include <TPad.h>
#include <TVector3.h>
#include <TString.h>
#include <TPRegexp.h>
#include <TGraph.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TSystem.h>
#include <TList.h>
#include <TGraph.h>
#include <TStopwatch.h>

#include <sys/stat.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <sstream>
#include <string>
#include <vector>
#include <math.h>

using namespace std;


//------------------------------------------------------------------------------
// Main method
void quick_ana(Int_t run_start, Int_t run_stop) {
	// Prevent canvases from being drawn.
	gROOT->SetBatch(kTRUE);
	gROOT->Reset();
	
	TStopwatch* clock = new TStopwatch();
	clock->Start();
	
	TString DataPath = "../../luca/stage0_root/";
	//Tstring DataPath = "/home/vince/LANL-DANCE/artie/ARTIE_QuickAnalyzer/";
	TString OutputPathTXT = "./bad_tstamps_files/";
	
	// Output file
	TFile* f_output = new TFile(Form("Analyzer_%d_to_%d_output.root",run_start, run_stop),"RECREATE"); // Output file (ROOT format)
	
	// Global histograms
	TH1F* h_CLIC_vs_run = new TH1F("h_CLIC_vs_run","CLIC vs run",1500,20500, 22000);
	TH1F* h_Q_vs_run = new TH1F("h_Q_vs_run","Qbeam vs run",1500,20500, 22000);
	TH1F* h_QCLIC_ratio = new TH1F("h_QCLIC_ratio","Qbeam/CLIC per timestamp",1000, 0, 100);
	
	TH1F* h_tstamp2_vs_run = new TH1F("h_tstamp2_vs_run","Tstamp2 per run",1e7, 0, 10e14);
	TH1F* h_tstamp3_vs_run = new TH1F("h_tstamp3_vs_run","Tstamp3 per run",1e7, 0, 10e14);
	TH1F* h_qbeam_vs_run = new TH1F("h_qbeam_vs_run","Qbeam per run",1e7, 0, 10e14);
	TH1F* h_clic_vs_run = new TH1F("h_clic_vs_run","Clic per run",1e7, 0, 10e14);
	
	
	// Global variables
	Long_t nb_tstamps_tot = 0;
	Long_t last_tstamp_run = 0;
	Int_t nb_valid_tstamp = 0;
	
	// ------------  FILE LOOP ------------ //
	for(Int_t run_nb = run_start; run_nb < run_stop +1; ++run_nb){
		
		TString InputFile = (TString) DataPath + Form("S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", run_nb);
		
		// read calibration source file
		TFile* fin = new TFile(InputFile, "READ");
		
		// Make sure file exists, exit otherwise
		if(fin->IsZombie()) {
			cout << "File " << fin->GetName() << " does not exist, it is skipped !" << endl;
			continue;
		} else {
			cout << "Entering file: " << fin->GetName() << endl;
		}
		
		// Open outfile txt file
		TString OutputFileTXT = (TString) OutputPathTXT + Form("bad_timestamps_run%d", run_nb) + ".txt" ;
		ofstream out_txtfile(OutputFileTXT.Data());
		
		// Laod branches
		TTree *artie = new TTree;
		artie= (TTree*)fin->Get("artie");
		
		Int_t evtno = 0, det_flag = 0;
		Double_t islow2 = 0, ifast2 = 0, tof2 = 0, timestamp2 = 0;
		Double_t islow3 = 0, ifast3 = 0, tof3 = 0, timestamp3 = 0;
		Double_t scaler_timestamp = 0, t0s = 0, Qbeam = 0, clic = 0;
		
		artie->SetBranchAddress("evtno",&evtno);
		artie->SetBranchAddress("det_flag",&det_flag);
		artie->SetBranchAddress("islow2",&islow2);
		artie->SetBranchAddress("ifast2",&ifast2);
		artie->SetBranchAddress("tof2",&tof2);
		artie->SetBranchAddress("timestamp2",&timestamp2);
		artie->SetBranchAddress("islow3",&islow3);
		artie->SetBranchAddress("ifast3",&ifast3);
		artie->SetBranchAddress("tof3",&tof3);
		artie->SetBranchAddress("timestamp3",&timestamp3);
		artie->SetBranchAddress("scaler_timestamp",&scaler_timestamp);
		artie->SetBranchAddress("t0s",&t0s);
		artie->SetBranchAddress("Qbeam",&Qbeam);
		artie->SetBranchAddress("clic",&clic);
		
		Int_t nevent = artie->GetEntries();
		cout << "Number of timestamps in this file: " << nevent << endl;
		nb_tstamps_tot += nevent;
		
		// Declare stuff before the loop
		Double_t previous_tstamp = 0;
		Int_t nb_bad_clic = 0.;
		
		// --------------------------------------- LOOP ------------------------------------- //
		for (Long_t evt=0; evt<nevent; ++evt) {
			
			artie->GetEntry(evt);
			
			if ( det_flag == 23 && max(timestamp2,timestamp3) != previous_tstamp ) {
				nb_valid_tstamp++;
				
				h_QCLIC_ratio->Fill(Qbeam/clic);
				
				if (Qbeam/clic < 25.7 || Qbeam/clic > 26.3) {
					out_txtfile << max(timestamp2,timestamp3) << " " << Qbeam << " " << clic << endl;
				}
				
				previous_tstamp = max(timestamp2,timestamp3);
				
				h_clic_vs_run->Fill(max(timestamp2,timestamp3) + last_tstamp_run, clic);
				h_qbeam_vs_run->Fill(max(timestamp2,timestamp3) + last_tstamp_run, Qbeam);
				h_tstamp2_vs_run->Fill(timestamp2 + last_tstamp_run);
				h_tstamp3_vs_run->Fill(timestamp3 + last_tstamp_run);
				//cout << max(timestamp2,timestamp3) + last_tstamp_run << " " << clic << endl;
			}
			if (evt == nevent -1) {
				last_tstamp_run += max(timestamp2,timestamp3);
			}
		}
		cout << last_tstamp_run << endl;
		// -----------------------------------------------------------------------------------//
		
		// Close stuff before closing the file
		out_txtfile.close();
		fin->Close();
	}
	// -------------------------------------------- //
	
	// Some output
	cout << "Total number of timestamps analyzed: " << nb_tstamps_tot << endl;
	cout << "Total number of 'valid' timestamps: " << nb_valid_tstamp << endl;
	
	// Write histograms
	f_output->cd();
	h_QCLIC_ratio->Write();
	h_clic_vs_run->Write();
	h_qbeam_vs_run->Write();
	h_tstamp2_vs_run->Write();
	h_tstamp3_vs_run->Write();
	
	f_output->Close();
	cout << "Done! And in " << clock->RealTime() << " s." << endl;
	
}

