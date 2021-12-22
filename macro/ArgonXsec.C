/*************************************************************************
    > File Name: AnalyzeHisto.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#include "AtlasStyle.C"
#include "Parameters.C"

#include <iostream>
#include <vector>

// Parameters

double eps = 1.e-100;
double n_LAr; // effective liquid argon density
double tofoffset = 0;
double flightPath = 0;
TGraph* grENDF = 0; // ENDF argon cross-section
TGraph* grENDF_conv = 0; // Convoluted ENDF argon cross-section
TGraph* grENDF_scaleX = 0;
TGraph* grENDF_conv_scaleX = 0;
TGraph* grWinters = 0; // Winters' argon cross-section measurement
TGraph* grWinters_scaleX = 0;
TFile* fLArInput = 0;
TFile* fGArInput = 0;
TFile* fOutput = 0;

// qbeam 
double qbeamtot_lar = 0;
double qbeamtot_gar = 0;
TH1D * hQbeam = new TH1D("qbeam","qbeam", 2, 0, 2);

// Backgrounds
TGraph * grlarbkgCount = 0;
TGraph * grlarbkgCount_high = 0;
TGraph * grlarbkgCount_low = 0;
TGraph * grgarbkgCount = 0;
TGraph * grgarbkgCount_high = 0;
TGraph * grgarbkgCount_low = 0;
//TGraph * grgarbkgCount_tof	=0;
TH1D *hEneLogBin_LAr_bkg = 0;
TH1D *hEneLogBin_LAr_bkg_high = 0;
TH1D *hEneLogBin_LAr_bkg_low = 0;
TH1D *hEneLogBin_GAr_bkg = 0;
TH1D *hEneLogBin_GAr_bkg_high = 0;
TH1D *hEneLogBin_GAr_bkg_low = 0;
//double LAr_bkg_scale = 1385.;
//double GAr_bkg_scale = 1.3;
double LAr_bkg_scale = 1.0;
double GAr_bkg_scale = 1.0;

TGraph * grlarbkgCount_tof = 0;
TGraph * grlarbkgCount_tof_high = 0;
TGraph * grlarbkgCount_tof_low = 0;
TGraph * grgarbkgCount_tof	=0;
TGraph * grgarbkgCount_tof_high = 0;
TGraph * grgarbkgCount_tof_low = 0;

TH1D *hTof_LAr_bkg = 0;
TH1D *hTof_LAr_bkg_high = 0;
TH1D *hTof_LAr_bkg_low = 0;
TH1D *hTof_GAr_bkg = 0;
TH1D *hTof_GAr_bkg_high = 0;
TH1D *hTof_GAr_bkg_low = 0;


// TOF spectra
TH1D *hTof_LAr = 0;
TH1D *hTof_GAr = 0;
TH1D *hTof_LAr_no_bkg = 0;
TH1D *hTof_GAr_no_bkg = 0;

// Transmission VS TOF (linear bin)
TH1D* hTrans_vs_tof = 0; // with background
TH1D* hTrans_vs_tof_no_bkg = 0; // without background
TH1D* hTrans_vs_tof_no_bkg_bound1 = 0; // without background
TH1D* hTrans_vs_tof_no_bkg_bound2 = 0; // without background
TGraphAsymmErrors* grTrans_vs_energy_no_bkg = 0;
TGraphAsymmErrors *grTrans_vs_energy_from_tof_no_bkg_total_error = 0;

// Transmission from Winters', ENDF, ENDF_conv
TH1D* hTrans_vs_tof_Winters = 0; 
TH1D* hTrans_vs_tof_ENDF = 0; 
TH1D* hTrans_vs_tof_ENDF_conv = 0; 

// Cross section VS TOF (linear bin)
TH1D *hXsec_vs_tof = 0;
TH1D *hXsec_vs_tof_no_bkg = 0;
TGraphAsymmErrors *grXsec_vs_tof = 0;
TGraphAsymmErrors *grXsec_vs_tof_no_bkg = 0;
TGraphAsymmErrors *grXsec_vs_tof_no_bkg_total_error = 0;
TGraphAsymmErrors *grXsec_vs_energy = 0;
TGraphAsymmErrors *grXsec_vs_energy_no_bkg = 0; 
TGraphAsymmErrors *grXsec_vs_energy_from_tof_no_bkg = 0;
TGraphAsymmErrors *grXsec_vs_energy_from_tof_no_bkg_total_error = 0;

// Energy spectra 
TH1D *hEneLinearBin_LAr = 0;
TH1D *hEneLinearBin_GAr = 0;
TH1D *hEneLogBin_LAr = 0;
TH1D *hEneLogBin_GAr = 0;
TH1D *hEneLinearBin_LAr_no_bkg = 0;
TH1D *hEneLinearBin_GAr_no_bkg = 0;
TH1D *hEneLogBin_LAr_no_bkg = 0;
TH1D *hEneLogBin_GAr_no_bkg = 0;

// Cross-section VS energy
TH1D* hTrans_vs_e_linearbin = 0;
TH1D* hTrans_vs_e_logbin = 0;
TH1D* hTrans_vs_e_logbin_no_bkg = 0;

TGraphAsymmErrors* grXsec_vs_e_linearbin = 0;
TGraphAsymmErrors* grXsec_vs_e_linearbin_no_bkg = 0;
TH1D* hXsec_vs_e_logbin = 0;
TH1D* hXsec_vs_e_logbin_no_bkg = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin_no_bkg = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin_no_bkg_convError = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin_no_bkg_convCorr = 0;

// Functions
void MergeFiles();
void LoadParameters();
void GetBackgrounds();
void Analyze();
void Draw(); 
double GetXsectionStatisticalErrors(double larCount, double larBkg, 
	                                 double garCount, double garBkg, 
                                   double larQbeam, double garQbeam);
std::vector<double> GetXsectionSystematicErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option);
std::vector<double> GetXsectionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option);
std::vector<double> GetTransmissionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option);
//------------------------------------------------------------------------------
// Main function
void ArgonXsec() {
	// set styles
	SetAtlasStyle();
	
	// Open output files
	fOutput = new TFile("../stage2_result/ArgonCrossSection.root", "recreate");
	
	// Merge files
	MergeFiles();
	fOutput->cd();
	hQbeam->Write();
	
	// Open input files
	fLArInput = new TFile("../stage1_processed/MergedLiquidArgon.root", "read");
	fGArInput = new TFile("../stage1_processed/MergedGaseousArgon.root", "read");
	
	// Load Parameters
	LoadParameters();

	// Calculate argon cross-section
	Analyze();
	
	// Make argon plots
	Draw();
	
//	// Close files
//  fLArInput->Close();
//  fGArInput->Close();
//  fOutput->Close();
	
}

void MergeFiles() {
	
	// ========== Merge liquid argon files ================
	TString MergedLArFileName = "../stage1_processed/MergedLiquidArgon.root";	
	TFile larcheck(MergedLArFileName);
	if(!larcheck.IsZombie()) gSystem->Exec(Form("rm %s", MergedLArFileName.Data()));	
	std::vector<int> LArRunNos = Parameters::Instance()->GetLArRuns();
	std::vector<int> GArRunNos = Parameters::Instance()->GetGArRuns();
	TString s = "";
	for(int i=0; i<LArRunNos.size(); i++) {
		TString thisfile = Form("../stage1_processed/Run_%d_output_L1.root", LArRunNos.at(i));
		TFile f(thisfile);
	  if(f.IsZombie()) {
	  	cout<<"Error: File "<<thisfile<<" not found!"<<endl;
      continue;
    }
    //double qbeam_lar = ((TH1I*)f.Get("LAr_hQbeamTot"))->GetBinContent(1)*1.0/1e3; // scaled down by 1e3
    double qbeam_lar = ((TH1I*)f.Get("LAr_hQbeamTot"))->GetBinContent(1)*1.0;
    cout<<"Run "<<LArRunNos.at(i)<<", qbeam_lar = "<<qbeam_lar<<endl;
	  qbeamtot_lar += qbeam_lar;
	  s = s + " " + thisfile;	
	}
	cout<<s.Data()<<endl;
	cout<<"Total liquid argon qbeam =  "<<qbeamtot_lar<<endl;
	hQbeam->SetBinContent(1, qbeamtot_lar);
	gSystem->Exec(Form("hadd %s %s", MergedLArFileName.Data(), s.Data()));
	
	// ========== Merge gaseous argon files ================
	
	TString MergedGArFileName = "../stage1_processed/MergedGaseousArgon.root";	
	TFile garcheck(MergedGArFileName);
	if(!garcheck.IsZombie()) gSystem->Exec(Form("rm %s", MergedGArFileName.Data()));	
	gSystem->Exec(Form("rm %s", MergedGArFileName.Data()));
	s = "";
	for(int i=0; i<GArRunNos.size(); i++) {
		TString thisfile = Form("../stage1_processed/Run_%d_output_L1.root", GArRunNos.at(i));
		TFile f(thisfile);
	  if(f.IsZombie()) {
	  	cout<<"Error: File "<<thisfile<<" not found!"<<endl;
      continue;
    }
	  //double qbeam_gar = ((TH1I*)f.Get("GAr_hQbeamTot"))->GetBinContent(1)*1.0/1e3; // scaled down by 1e3
	  double qbeam_gar = ((TH1I*)f.Get("GAr_hQbeamTot"))->GetBinContent(1);
    cout<<"Run "<<GArRunNos.at(i)<<", qbeam_gar = "<<qbeam_gar<<endl;
	  qbeamtot_gar += qbeam_gar;
	  s = s + " " + thisfile;	
	}
	cout<<s.Data()<<endl;
	cout<<"Total gaseour argon qbeam =  "<<qbeamtot_gar<<endl;
	hQbeam->SetBinContent(2, qbeamtot_gar);
	gSystem->Exec(Form("hadd %s %s", MergedGArFileName.Data(), s.Data()));
	
}

void LoadParameters() {
	//////////////////////////// Get cross-sections //////////////////////////////////////
  n_LAr = Parameters::Instance()->GetColumnDensity("Argon"); 	
  flightPath = Parameters::GetFlightPath();
	tofoffset = Parameters::GetTofOffset();
  grENDF = Parameters::Instance()->GetENDFArgon();
  grENDF_conv = Parameters::Instance()->GetENDFArgon_Convoluted();
  grWinters = Parameters::GetWintersXsec();  	
  grENDF_scaleX = new TGraph(grENDF->GetN());
  for(int i=0;i<grENDF->GetN();i++) {
  	double x = grENDF->GetPointX(i);
  	double y = grENDF->GetPointY(i);
    grENDF_scaleX->SetPoint(i, x/1000, y);	
  }
  grENDF_conv_scaleX = new TGraph(grENDF_conv->GetN());
  for(int i=0;i<grENDF_conv->GetN();i++) {
  	double x = grENDF_conv->GetPointX(i);
  	double y = grENDF_conv->GetPointY(i);
    grENDF_conv_scaleX->SetPoint(i, x/1000, y);	
  }
  grWinters_scaleX = new TGraph(grWinters->GetN());
  for(int i=0;i<grWinters->GetN();i++) {
  	double x = grWinters->GetPointX(i);
  	double y = grWinters->GetPointY(i);
    grWinters_scaleX->SetPoint(i, x/1000, y);	
  }
 	
	/////////////////////////// Get TOF spectra from files ///////////////////////////////
  hTof_LAr = (TH1D*)fLArInput->Get("LAr_tof_linearbin");
  hTof_GAr = (TH1D*)fGArInput->Get("GAr_tof_linearbin");
  hTof_LAr->RebinX(2); // this rebinning should not be changed if use Luca's TOF background
  hTof_GAr->RebinX(2); // this rebinning should not be changed if use Luca's TOF background
  hTof_GAr->SetTitle("Time-of-Flight");
	hTof_GAr->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_GAr->GetYaxis()->SetTitle("Count [/20ns]");
  hTof_LAr->SetTitle("Time-of-Flight");
  hTof_LAr->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_LAr->GetYaxis()->SetTitle("Count [/20ns]");
  
  /////////////////////////// Tranmission VS TOF (linear bin) //////////////////////////
	hTrans_vs_tof = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof->Reset();
	hTrans_vs_tof->SetNameTitle("Trans_vs_tof","Transmission VS TOF (linear bin)");
	hTrans_vs_tof->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_tof_no_bkg = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_no_bkg->Reset();
	hTrans_vs_tof_no_bkg->SetNameTitle("Trans_vs_tof_no_bkg","Transmission_no_bkg");
	hTrans_vs_tof_no_bkg->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof_no_bkg->GetYaxis()->SetTitle("Transmission");
	
	hTrans_vs_tof_no_bkg_bound1 = (TH1D*)hTrans_vs_tof_no_bkg->Clone();
	hTrans_vs_tof_no_bkg_bound1->SetNameTitle("Trans_vs_tof_bound1","Transmission VS TOF (linear bin)");
	hTrans_vs_tof_no_bkg_bound2 = (TH1D*)hTrans_vs_tof_no_bkg->Clone();
	hTrans_vs_tof_no_bkg_bound2->SetNameTitle("Trans_vs_tof_bound2","Transmission VS TOF (linear bin)");
	
	
	/////////////////////////// Tranmission VS TOF (Winters, ENDF, ENDF_conv) //////////////////////////
	hTrans_vs_tof_Winters = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_Winters->Reset();
  hTrans_vs_tof_Winters->SetNameTitle("Trans_vs_tof_Winters","Transmission VS TOF (linear bin)");
  hTrans_vs_tof_ENDF = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_ENDF->Reset();
  hTrans_vs_tof_ENDF->SetNameTitle("Trans_vs_tof_ENDF","Transmission VS TOF (linear bin)");
  hTrans_vs_tof_ENDF_conv = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_ENDF_conv->Reset();
  hTrans_vs_tof_ENDF_conv->SetNameTitle("Trans_vs_tof_ENDF_conv","Transmission VS TOF (linear bin)");
	
	/////////////////////////// Cross-section VS TOF (linear bin) //////////////////////////
	hXsec_vs_tof = (TH1D*)hTof_LAr->Clone(); // with bkg
	hXsec_vs_tof->Reset();
	grXsec_vs_tof = new TGraphAsymmErrors();
	grXsec_vs_tof->SetName("xsec_vs_tof");
	grXsec_vs_tof->SetTitle("Cross-section");
	grXsec_vs_tof->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_tof_no_bkg = (TH1D*)hTof_LAr->Clone(); // without bkg
	hXsec_vs_tof_no_bkg->Reset();
	grXsec_vs_tof_no_bkg = new TGraphAsymmErrors(hTof_LAr->GetNbinsX());
	grXsec_vs_tof_no_bkg->SetName("xsec_vs_tof_no_bkg");
	grXsec_vs_tof_no_bkg->SetTitle("Cross-section_vs_TOF_no_bkg");
	grXsec_vs_tof_no_bkg->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	grXsec_vs_tof_no_bkg_total_error = new TGraphAsymmErrors(hTof_LAr->GetNbinsX());
	grXsec_vs_tof_no_bkg_total_error->SetName("xsec_vs_tof_no_bkg_total_error");
	grXsec_vs_tof_no_bkg_total_error->SetTitle("Cross-section_vs_TOF_no_bkg_total_error");
	grXsec_vs_tof_no_bkg_total_error->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof_no_bkg_total_error->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	
	/////////////////////////// Cross-section VS Energy (converted from TOF) //////////////////////////
	grXsec_vs_energy = new TGraphAsymmErrors();
	grXsec_vs_energy->SetName("xsec_vs_energy_from_tof");
	grXsec_vs_energy->SetTitle("Cross-section_vs_energy_from_tof");
	grXsec_vs_energy->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_energy->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	grXsec_vs_energy_no_bkg = new TGraphAsymmErrors();
	grXsec_vs_energy_no_bkg->SetName("xsec_vs_energy_from_tof_no_bkg");
	grXsec_vs_energy_no_bkg->SetTitle("Cross-section_vs_energy_from_tof_no_bkg");
	grXsec_vs_energy_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_energy_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	
	////////////////////////// Get energy histograms from files  ////////////////////////////
  hEneLinearBin_LAr = (TH1D*)fLArInput->Get("LAr_energy_linearbin");
  hEneLinearBin_GAr = (TH1D*)fGArInput->Get("GAr_energy_linearbin");
  hEneLogBin_LAr = (TH1D*)fLArInput->Get("LAr_energy_logbin");
  hEneLogBin_GAr = (TH1D*)fGArInput->Get("GAr_energy_logbin");
  hEneLogBin_LAr->RebinX(2);
  hEneLogBin_GAr->RebinX(2);
  hEneLinearBin_LAr->SetNameTitle("LAr_energy_linearbin", "Energy (linear bin)");      
  hEneLinearBin_LAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLinearBin_LAr->GetYaxis()->SetTitle("Count [/2KeV]");
  hEneLinearBin_GAr->SetNameTitle("GAr_energy_linearbin", "Energy (linear bin)");  
  hEneLinearBin_GAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLinearBin_GAr->GetYaxis()->SetTitle("Count [/2KeV]");
  hEneLogBin_LAr->SetNameTitle("LAr_energy_logbin", "Energy (log bin)");      
  hEneLogBin_LAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_LAr->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_GAr->SetNameTitle("GAr_energy_logbin", "Energy (log bin)");  
  hEneLogBin_GAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_GAr->GetYaxis()->SetTitle("Count [/bin]");
  
  
  ////////////////////////// Book background histograms ///////////////////////////////////
  hEneLinearBin_LAr_no_bkg = (TH1D*)hEneLinearBin_LAr->Clone(); hEneLinearBin_LAr_no_bkg->Reset();
  hEneLinearBin_LAr_no_bkg->SetNameTitle("LAr_no_bkg_linearbin", "LAr_no_bkg_linearbin");
  hEneLinearBin_GAr_no_bkg = (TH1D*)hEneLinearBin_LAr->Clone(); hEneLinearBin_GAr_no_bkg->Reset();
  hEneLinearBin_GAr_no_bkg->SetNameTitle("GAr_no_bkg_linearbin", "GAr_no_bkg_linearbin");
  hEneLogBin_LAr_no_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_LAr_no_bkg->Reset();
  hEneLogBin_LAr_no_bkg->SetNameTitle("LAr_no_bkg_logbin", "LAr_no_bkg_logbin");
  hEneLogBin_GAr_no_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_GAr_no_bkg->Reset();
  hEneLogBin_GAr_no_bkg->SetNameTitle("GAr_no_bkg_logbin", "GAr_no_bkg_logbin");
  hEneLogBin_LAr_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_LAr_bkg->Reset();
  hEneLogBin_LAr_bkg->SetNameTitle("LAr_bkg_logbin", "LAr_bkg_logbin");
  hEneLogBin_GAr_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_GAr_no_bkg->Reset();
  hEneLogBin_GAr_bkg->SetNameTitle("GAr_bkg_logbin", "GAr_bkg_logbin");
  
  hTof_LAr_no_bkg = (TH1D*)hTof_LAr->Clone(); hTof_LAr_no_bkg->Reset();
  hTof_LAr_no_bkg->SetNameTitle("LAr_no_bkg_tof", "LAr_no_bkg_tof");
  hTof_GAr_no_bkg = (TH1D*)hTof_LAr->Clone(); hTof_GAr_no_bkg->Reset();
  hTof_GAr_no_bkg->SetNameTitle("GAr_no_bkg_tof", "GAr_no_bkg_tof");
  hTof_LAr_bkg = (TH1D*)hTof_LAr->Clone(); hTof_LAr_bkg->Reset();
  hTof_LAr_bkg->SetNameTitle("LAr_bkg_tof", "LAr_bkg_tof");
  hTof_GAr_bkg = (TH1D*)hTof_LAr->Clone(); hTof_GAr_no_bkg->Reset();
  hTof_GAr_bkg->SetNameTitle("GAr_bkg_tof", "GAr_bkg_tof");
  
  
  ////////////////////////// Tranmission vs energy ///////////////////////////////////////
	hTrans_vs_e_linearbin = (TH1D*)hEneLinearBin_LAr->Clone();
	hTrans_vs_e_linearbin->Reset();
	hTrans_vs_e_linearbin->SetNameTitle("Trans_vs_e_linearbin","Transmission(linear bin)");
	hTrans_vs_e_linearbin->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_linearbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin = (TH1D*)hEneLogBin_LAr->Clone();
	hTrans_vs_e_logbin->Reset();
	hTrans_vs_e_logbin->SetNameTitle("Trans_vs_e_logbin","Transmission(log bin)");
	hTrans_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin_no_bkg = (TH1D*)hEneLogBin_LAr->Clone();
	hTrans_vs_e_logbin_no_bkg->Reset();
	hTrans_vs_e_logbin_no_bkg->SetNameTitle("Trans_vs_e_logbin_no_bkg","Transmission(log bin)");
	hTrans_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("Transmission");
	
	/////////////////////////// Cross-section vs energy ///////////////////////////////////		
	//hXsec_vs_e_linearbin = (TH1D*)hEneLinearBin_LAr->Clone();
	//hXsec_vs_e_linearbin->Reset();
	grXsec_vs_e_linearbin = new TGraphAsymmErrors();  
	grXsec_vs_e_linearbin->SetName("xsec_vs_e_linearbin"); 
	grXsec_vs_e_linearbin->SetTitle("Cross-section (linear bin)");          
	grXsec_vs_e_linearbin->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_e_linearbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");   
	//grXsec_vs_e_linearbin_no_bkg = (TH1D*)hEneLinearBin_LAr->Clone();
	//grXsec_vs_e_linearbin_no_bkg->Reset();
	grXsec_vs_e_linearbin_no_bkg = new TGraphAsymmErrors();
	grXsec_vs_e_linearbin_no_bkg->SetName("xsec_vs_e_linearbin_no_bkg"); 
	grXsec_vs_e_linearbin_no_bkg->SetTitle("Cross-section (linear bin)");
	grXsec_vs_e_linearbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_e_linearbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	
	hXsec_vs_e_logbin = (TH1D*)hEneLogBin_LAr->Clone();
	hXsec_vs_e_logbin->Reset();
	hXsec_vs_e_logbin->SetNameTitle("xsec_vs_e_logbin","Cross-section (log bin)");
	hXsec_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_e_logbin_no_bkg = (TH1D*)hEneLogBin_LAr->Clone();
	hXsec_vs_e_logbin_no_bkg->Reset();
	hXsec_vs_e_logbin_no_bkg->SetNameTitle("xsec_vs_e_logbin_no_bkg","Cross-section after bkg subtraction (log bin)");
	hXsec_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
//	grXsec_vs_e_logbin = new TGraphAsymmErrors();  
//	grXsec_vs_e_logbin->SetName("xsec_vs_e_logbin"); 
//	grXsec_vs_e_logbin->SetTitle("Cross-section (linear bin)");          
//	grXsec_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
//	grXsec_vs_e_logbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");   

//	grXsec_vs_e_logbin_no_bkg = new TGraphAsymmErrors();
//	grXsec_vs_e_logbin_no_bkg->SetName("xsec_vs_e_logbin_no_bkg"); 
//	grXsec_vs_e_logbin_no_bkg->SetTitle("Cross-section (linear bin)");
//	grXsec_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
//	grXsec_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	
	//////////////////////////// Get backgrounds from files /////////////////////////////////
//  TFile* fLAr_bkg = new TFile("../Background/bkg_lar.root", "read");  
//  TFile* fGAr_bkg = new TFile("../Background/bkg_arboil.root", "read");  
//  grlarbkgCount = (TGraph*)fLAr_bkg->Get("g_lar_bkg");
//  grlarbkgCount_high = (TGraph*)fLAr_bkg->Get("g_lar_bkg_up");
//  grlarbkgCount_low = (TGraph*)fLAr_bkg->Get("g_lar_bkg_low");
//  grgarbkgCount = (TGraph*)fGAr_bkg->Get("g_bkg_arboil");
//  grgarbkgCount_high = (TGraph*)fGAr_bkg->Get("g_bkg_arboil_up");
//  grgarbkgCount_low = (TGraph*)fGAr_bkg->Get("g_bkg_arboil_low");	
  
  TFile* fLAr_bkg = new TFile("../Background/ARTIE_Backgrounds.root", "read");  
//  TFile* fGAr_bkg = new TFile("../Background/ARTIE_Background_GAr_flat.root", "read"); 
  TFile* fGAr_bkg = new TFile("../Background/ARTIE_Backgrounds.root", "read");  
//  TFile* fGAr_bkg = new TFile("../Background/ARTIE_Background_Alum.root", "read");
  grlarbkgCount = (TGraph*)fLAr_bkg->Get("g_LAr_E_bkg");
  grlarbkgCount_high = (TGraph*)fLAr_bkg->Get("g_LAr_E_bkg_up");
  grlarbkgCount_low = (TGraph*)fLAr_bkg->Get("g_LAr_E_bkg_low");
  grgarbkgCount = (TGraph*)fGAr_bkg->Get("g_GAr_E_bkg");
  grgarbkgCount_high = (TGraph*)fGAr_bkg->Get("g_GAr_E_bkg_up");
  grgarbkgCount_low = (TGraph*)fGAr_bkg->Get("g_GAr_E_bkg_low");
  
  // scale backgrounds
  for (int i=0;i<grgarbkgCount->GetN();i++) {
  	grgarbkgCount->SetPointY(i, grgarbkgCount->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_high->SetPointY(i, grgarbkgCount_high->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_low->SetPointY(i, grgarbkgCount_low->GetPointY(i)*GAr_bkg_scale);
  }
  for (int i=0;i<grlarbkgCount->GetN();i++) {
  	grlarbkgCount->SetPointY(i, grlarbkgCount->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_high->SetPointY(i, grlarbkgCount_high->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_low->SetPointY(i, grlarbkgCount_low->GetPointY(i)*LAr_bkg_scale);
  }
  
//  // get background in TOF domain
//  // background estimate using alum for qbeam = 1.18e9
//  double alpha = 1.0;
//  double Tm, Treal, Cout, Bout;
//	grgarbkgCount_tof = new TGraph();
//	// 35 keV 15 us
//	Tm = 0.157;
//	Treal = 0.007;
//	Cout = 554;
//	Bout = (Tm-Treal)/(alpha-Treal)*Cout;
//	grgarbkgCount_tof->SetPoint(0,15000, Bout);
//	// 88 keV 24 us
//	Tm = 0.114;
//	Treal = 0.05;
//	Cout = 171;
//	Bout = (Tm-Treal)/(alpha-Treal)*Cout;
//	grgarbkgCount_tof->SetPoint(1,24000, Bout); 

  // background in tof
  TFile *fLAr_bkg_tof = new TFile("../Background/ARTIE_Background_tof_LAr.root", "READ");
  TFile* fGAr_bkg_tof = new TFile("../Background/ARTIE_Background_tof_GAr.root", "READ");
  grlarbkgCount_tof = (TGraph *)fLAr_bkg_tof->Get("grint_TOF");
  grlarbkgCount_tof_high = (TGraph*)fLAr_bkg_tof->Get("grint_TOF_up");
  grlarbkgCount_tof_low = (TGraph*)fLAr_bkg_tof->Get("grint_TOF_low");
  grgarbkgCount_tof = (TGraph*)fGAr_bkg_tof->Get("grint_TOF");
  grgarbkgCount_tof_high = (TGraph*)fGAr_bkg_tof->Get("grint_TOF_up");
  grgarbkgCount_tof_low = (TGraph*)fGAr_bkg_tof->Get("grint_TOF_low");
  
   // scale backgrounds in tof
  for (int i=0;i<grlarbkgCount_tof->GetN();i++) {
  	grgarbkgCount_tof->SetPointY(i, grgarbkgCount_tof->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_tof_high->SetPointY(i, grgarbkgCount_tof_high->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_tof_low->SetPointY(i, grgarbkgCount_tof_low->GetPointY(i)*GAr_bkg_scale);
  }
  for (int i=0;i<grlarbkgCount->GetN();i++) {
  	grlarbkgCount_tof->SetPointY(i, grlarbkgCount_tof->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_tof_high->SetPointY(i, grlarbkgCount_tof_high->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_tof_low->SetPointY(i, grlarbkgCount_tof_low->GetPointY(i)*LAr_bkg_scale);
  }
}
	
void Analyze() {
	double tof, energy, binwidth, binLow, binHigh;
	double energyError_minus, energyError_plus;
	double larCount, garCount, larError, garError;
	double larCount_no_bkg, larCount_no_bkg_Error, garCount_no_bkg, garCount_no_bkg_Error;
	double larCount_no_bkg_bound1, larCount_no_bkg_bound2;
	double garCount_no_bkg_bound1, garCount_no_bkg_bound2;
	double transCoeff, transCoeff_bound1, transCoeff_bound2;
	double transCoeffError, transCoeff_high, transCoeff_low;
	double larbkgCount, larbkgCount_high, larbkgCount_low, garbkgCount, garbkgCount_high, garbkgCount_low;
	double larbkgCountError_plus, larbkgCountError_minus, garbkgCountError_plus, garbkgCountError_minus;
  double xsec, xsec_low, xsec_high, xsec_bound1, xsec_bound2, xsec_endf, xsec_endf_conv;
  double xsecStatError, xsecError_plus, xsecError_minus;
  double transError_plus, transError_minus;
  
  // Number of events in ROI (30 keV to 70 keV)
  double tof_low = Parameters::GetTOFFromEnergy(flightPath, 70.0, tofoffset);
  double tof_high = Parameters::GetTOFFromEnergy(flightPath, 30.0, tofoffset);
  int tof_bin_low = tof_low*1e3/hTof_LAr->GetBinWidth(1); // bin size is same for all bins
  int tof_bin_high = tof_high*1e3/hTof_LAr->GetBinWidth(1);
  cout<<"ROI in TOF: ("<<tof_low<<", "<<tof_high<<")"<<endl;
  cout<<"ROI in bin: ("<<tof_bin_low<<", "<<tof_bin_high<<")"<<endl;
  cout<<"Number of neutrons in ROI:"<<endl;
  cout<<"liquid argon target: " <<hTof_LAr->Integral(tof_bin_low , tof_bin_high)<<endl;
  cout<<"gaseous argon target: " <<hTof_GAr->Integral(tof_bin_low , tof_bin_high)<<endl;

  // loop over linear TOF bins (before background subtraction)
  
  for(int i=0; i<= hTof_LAr->GetNbinsX(); i++) { 	
  	tof = hTof_LAr->GetBinCenter(i+1);
    transCoeff = 1.;
    xsec = 9999;
    larError = 0, garError = 0, xsecStatError = 0;
    larCount = hTof_LAr->GetBinContent(i+1);
    garCount = hTof_GAr->GetBinContent(i+1);   
    larError = TMath::Sqrt(larCount)/larCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); // statistical error only
    xsecStatError = (1./n_LAr)*transCoeffError;     
    if(garCount>0.) {
    	transCoeff = larCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_tof->SetBinContent(i+1, transCoeff);
      hTrans_vs_tof->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.02) {
      xsec = -1.0*log(transCoeff)/n_LAr; 
    }
    else xsec = 9999;
    if(tof<1e7 && xsec>0 && xsec!=9999) {
    	grXsec_vs_tof->SetPoint(i, tof, xsec);	
    	grXsec_vs_tof->SetPointError(i, 0, 0, xsecStatError, xsecStatError);
    }	
    hXsec_vs_tof->SetBinContent(i+1,xsec);
    hXsec_vs_tof->SetBinError(i+1, xsecStatError);
    
  }
  fOutput->cd(); hTrans_vs_tof->Write(); grXsec_vs_tof->Write();

  // loop over linear TOF bins (after backkground subtraction)
    
  std::vector<double> vec_tof;
  std::vector<double> vec_xsec_tof;    
  std::vector<double> vec_energy;
  std::vector<double> vec_energy_Error_plus;
  std::vector<double> vec_energy_Error_minus;
  std::vector<double> vec_xsec_tof_stat_error;
  std::vector<double> vec_xsec_tof_total_Error_minus;
  std::vector<double> vec_xsec_tof_total_Error_plus;
  
  std::vector<double> vec_trans_tof; 
  std::vector<double> vec_trans_tof_total_Error_minus;
  std::vector<double> vec_trans_tof_total_Error_plus;
  	
  for(int i=0; i<=hTof_LAr_no_bkg->GetNbinsX(); i++) {
  	binwidth = hTof_LAr_no_bkg->GetBinWidth(i+1);
    binLow =  hTof_LAr_no_bkg->GetBinLowEdge(i+1);
  	binHigh = binLow + binwidth;
  	
  	tof = hTof_LAr_no_bkg->GetBinCenter(i+1);
  	energy = Parameters::GetEnergyFromTOF(flightPath, tof*1e-3, tofoffset)*1000;
  	double energyLow = Parameters::GetEnergyFromTOF(flightPath, binLow*1e-3, tofoffset)*1000;
  	double energyHigh = Parameters::GetEnergyFromTOF(flightPath, binHigh*1e-3, tofoffset)*1000;
  	
  	
//  	if(energy<1000) continue;
    transCoeff = 1.;
    xsec = 0;
    larCount = hTof_LAr->GetBinContent(i+1);
    garCount = hTof_GAr->GetBinContent(i+1); 
    
    larError = TMath::Sqrt(larCount)/larCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_LAr)*transCoeffError;
  	
  	larbkgCount = grlarbkgCount_tof->Eval(tof) * (qbeamtot_lar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns
  	larbkgCount_low = grlarbkgCount_tof_low->Eval(tof) * (qbeamtot_lar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	larbkgCount_high = grlarbkgCount_tof_high->Eval(tof) * (qbeamtot_lar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	garbkgCount = grgarbkgCount_tof->Eval(tof) * (qbeamtot_gar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	garbkgCount_low = grgarbkgCount_tof_low->Eval(tof) * (qbeamtot_gar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	garbkgCount_high = grgarbkgCount_tof_high->Eval(tof) * (qbeamtot_gar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	
  	// background must be greater than 0
  	if(larbkgCount<0) larbkgCount = 0.; 
  	if(garbkgCount<0) garbkgCount = 0.; 
  	if(larbkgCount_low<0) larbkgCount_low = 0.; 
  	if(garbkgCount_low<0) garbkgCount_low = 0.; 
  	if(larbkgCount_high<0) larbkgCount_high = 0.; 
  	if(garbkgCount_high<0) garbkgCount_high = 0.; 
  		
  	// nominal cross section
  	if(larCount < larbkgCount) larbkgCount = larCount-eps;
  	if(garCount < garbkgCount) garbkgCount = garCount-eps;
  	larCount_no_bkg = larCount - larbkgCount;	
  	garCount_no_bkg = garCount - garbkgCount;	
  	
  	//cout<<tof<<", "<<larCount<<", "<<larbkgCount<<", "<<garCount<<", "<<garbkgCount<<endl; 
  	hTof_LAr_no_bkg->SetBinContent(i+1, larCount_no_bkg);  
    hTof_GAr_no_bkg->SetBinContent(i+1, garCount_no_bkg);  
    hTof_LAr_bkg->SetBinContent(i+1, larbkgCount);  
    hTof_GAr_bkg->SetBinContent(i+1, garbkgCount); 
    
    if(garCount_no_bkg>0.) {
    	transCoeff = larCount_no_bkg*1.0/garCount_no_bkg*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_tof_no_bkg->SetBinContent(i+1, transCoeff);
      hTrans_vs_tof_no_bkg->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.) {
      xsec = (-1.0*log(transCoeff))/n_LAr; 
      if(energy>70e3&&energy<85e3) cout<<"nominal: "<<energy<<", "<<larCount/qbeamtot_lar*qbeamtot_gar<<", "<<larbkgCount/qbeamtot_lar*qbeamtot_gar<<", "<<garCount<<", "<<garbkgCount<<endl;
    }
    else xsec = 9999;
    	
    // Get statistical Error
    double statError_tof = GetXsectionStatisticalErrors(larCount, larbkgCount, 
                                      garCount, garbkgCount, 
  	                                  qbeamtot_lar, qbeamtot_gar);
    
    if(energy>50e3 && energy <70e3) {
    	cout<<energy<<", "<<transCoeff<<endl;
    }
    	
    if(tof<1e7 && xsec>0 && xsec<9999) {
    	grXsec_vs_tof_no_bkg->SetPoint(i, tof, xsec);
    	grXsec_vs_tof_no_bkg->SetPointError(i, 0, 0, statError_tof, statError_tof);
    }
    
    hXsec_vs_tof_no_bkg->SetBinContent(i+1,xsec);
    hXsec_vs_tof_no_bkg->SetBinError(i+1, statError_tof);
    
    // cross section bound 1 (cross section upper bound)
    
    if(larCount < larbkgCount_high) larbkgCount_high = larCount-eps;
  	if(garCount < garbkgCount_low) garbkgCount_low = garCount-eps;
    
    larCount_no_bkg_bound1 = larCount - larbkgCount_high;
    garCount_no_bkg_bound1 = garCount - garbkgCount_low;	
    if(garCount_no_bkg_bound1>0.) {
      transCoeff_bound1 = larCount_no_bkg_bound1*1.0/garCount_no_bkg_bound1*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_tof_no_bkg_bound1->SetBinContent(i+1, transCoeff_bound1);
    }
    //if(transCoeff_bound1>0.0) {
    //  xsec_bound1 = (-1.0*log(transCoeff_bound1))/n_LAr;
    //  if(energy>70e3&&energy<85e3) cout<<"upper bound: "<<energy<<", "<<larCount/qbeamtot_lar*qbeamtot_gar<<", "<<larbkgCount_high/qbeamtot_lar*qbeamtot_gar<<", "<<garCount<<", "<<garbkgCount_low<<endl;
    //}
    else xsec_bound1 = 9999;
    
    // cross section bound 2 (cross section lower bound)
    if(larCount < larbkgCount_low) larbkgCount_low = larCount-eps;
  	if(garCount < garbkgCount_high) garbkgCount_high = garCount-eps;
    larCount_no_bkg_bound2 = larCount - larbkgCount_low;	
    garCount_no_bkg_bound2 = garCount - garbkgCount_high;
    //if(garCount_no_bkg_bound2>0.) {
    //  transCoeff_bound2 = larCount_no_bkg_bound2*1.0/garCount_no_bkg_bound2*(qbeamtot_gar*1.0/qbeamtot_lar);
    //  hTrans_vs_tof_no_bkg_bound2->SetBinContent(i+1, transCoeff_bound2);
    //}
    if(transCoeff_bound2>0.0) {
      xsec_bound2 = (-1.0*log(transCoeff_bound2))/n_LAr;
      if(energy>70e3&&energy<85e3) cout<<"lower bound: "<<energy<<", "<<larCount/qbeamtot_lar*qbeamtot_gar<<", "<<larbkgCount_low/qbeamtot_lar*qbeamtot_gar<<", "<<garCount<<", "<<garbkgCount_high<<endl;
    }
    else xsec_bound2 = 9999;
    	
    xsec_low = xsec_bound2;
    xsec_high = xsec_bound1;
    
    std::vector<double> transErrors = GetTransmissionTotalErrors(larCount, larbkgCount, larbkgCount_low, larbkgCount_high,
                                                     garCount, garbkgCount, garbkgCount_low, garbkgCount_high,
  	                                                 qbeamtot_lar, qbeamtot_gar,
  	                                                 xsec, xsec_low, xsec_high,"normal");
    //if(energy>45e3&&energy<65e3) cout<<transCoeff<<", "<<transCoeff_bound2<<", "<<transCoeff_bound1
    //    <<", "<<transCoeff*(1+transErrors.at(1))<<", "<<transCoeff*(1-transErrors.at(0))<<endl;	
    
    	
//    if(xsec_bound1>=xsec && xsec_bound2<=xsec) {
//    	xsec_high = xsec_bound1;
//    	xsec_low = xsec_bound2;
//    }
//    else if (xsec_bound2>=xsec && xsec_bound1<=xsec) {
//    	xsec_high = xsec_bound2;
//    	xsec_low = xsec_bound1;
//    }
//    else {cout<<"Attention: Error in background subtraction!"<<endl;}
  	//cout<<energy/1e3<<", "<<xsec_low<<", "<<xsec<<", "<<xsec_high<<endl;
  	
    // Get total error
  	std::vector<double> totalErrors_tof = GetXsectionTotalErrors(larCount, larbkgCount, larbkgCount_low, larbkgCount_high,
                                                     garCount, garbkgCount, garbkgCount_low, garbkgCount_high,
  	                                                 qbeamtot_lar, qbeamtot_gar,
  	                                                 xsec, xsec_low, xsec_high,"conservative");
    if(tof<1e7 && xsec>0 && xsec<9999) {
    	grXsec_vs_tof_no_bkg_total_error->SetPoint(i, tof, xsec);
    	grXsec_vs_tof_no_bkg_total_error->SetPointError(i, 0, 0, totalErrors_tof.at(0), totalErrors_tof.at(1));
    }
    
    if(xsec<9999) {
      vec_tof.push_back(tof);
      vec_energy.push_back(energy);
      vec_energy_Error_minus.push_back(energy - energyLow);
      vec_energy_Error_plus.push_back(energyHigh - energy);
      vec_xsec_tof.push_back(xsec);
      vec_xsec_tof_stat_error.push_back(statError_tof);
      vec_xsec_tof_total_Error_minus.push_back(totalErrors_tof.at(0));
      vec_xsec_tof_total_Error_plus.push_back(totalErrors_tof.at(1));
      vec_trans_tof.push_back(transCoeff);
      vec_trans_tof_total_Error_minus.push_back(totalErrors_tof.at(1)*n_LAr*transCoeff);
      vec_trans_tof_total_Error_plus.push_back(totalErrors_tof.at(0)*n_LAr*transCoeff);
    }
    
  }
  fOutput->cd(); hTrans_vs_tof_no_bkg->Write(); hTrans_vs_tof_no_bkg_bound1->Write(); hTrans_vs_tof_no_bkg_bound2->Write(); grXsec_vs_tof_no_bkg->Write();
  
  // Convert TOF bins to Energy (after background subtraction)
  grXsec_vs_energy_from_tof_no_bkg = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_no_bkg->SetName("grXsec_vs_energy_from_tof_no_bkg_stat_error");
  grXsec_vs_energy_from_tof_no_bkg->SetTitle("grXsec_vs_energy_from_tof_no_bkg_stat_error");
//  for(int i=0;i<hXsec_vs_tof->GetNbinsX();i++) {
//  	tof = hXsec_vs_tof->GetBinCenter(i+1)*1e-3;
//  	energy = Parameters::GetEnergyFromTOF(flightPath, tof, tofoffset)*1000;
//  	xsec = hXsec_vs_tof_no_bkg->GetBinContent(i+1);
//  	xsecStatError = hXsec_vs_tof_no_bkg->GetBinError(i+1);
//  	xsecError_plus = sqrt(pow(xsecStatError, 2) + pow(xsec*0.01, 2) + pow(xsec*0.012, 2) + pow(xsec*0.009, 2) + pow(xsec*0.004, 2));
//    xsecError_minus = sqrt(pow(xsecStatError, 2) + pow(xsec*0.01, 2) + pow(xsec*0.012, 2) + pow(xsec*0.009, 2) + pow(xsec*0.004, 2) + pow(xsec*0.038, 2));
//    grXsec_vs_energy_from_tof_no_bkg->SetPoint(i, energy/1e3, xsec);	    
//    grXsec_vs_energy_from_tof_no_bkg->SetPointError(i, 0, 0, xsecError_minus, xsecError_plus); 
//  }
  for(int i=0;i<vec_tof.size();i++) {
  	//tof = vec_tof.at(i)*1e-3;
  	//energy = Parameters::GetEnergyFromTOF(flightPath, tof, tofoffset)*1000;
    grXsec_vs_energy_from_tof_no_bkg->SetPoint(i, vec_energy.at(i)/1e3, vec_xsec_tof.at(i));	    
    //grXsec_vs_energy_from_tof_no_bkg->SetPointError(i, vec_energy_Error_minus.at(i)/1e3, vec_energy_Error_plus.at(i)/1e3, vec_xsec_tof_stat_error.at(i), vec_xsec_tof_stat_error.at(i)); 
    grXsec_vs_energy_from_tof_no_bkg->SetPointError(i, 0, 0, vec_xsec_tof_stat_error.at(i), vec_xsec_tof_stat_error.at(i));
  }
  fOutput->cd(); grXsec_vs_energy_from_tof_no_bkg->Write(); grXsec_vs_energy_from_tof_no_bkg->Write();
  
  grTrans_vs_energy_from_tof_no_bkg_total_error = new TGraphAsymmErrors(vec_tof.size());
  grTrans_vs_energy_from_tof_no_bkg_total_error->SetName("grTrans_vs_energy_from_tof_no_bkg_total_error");
  grTrans_vs_energy_from_tof_no_bkg_total_error->SetTitle("grTrans_vs_energy_from_tof_no_bkg_total_error");
  grXsec_vs_energy_from_tof_no_bkg_total_error = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_no_bkg_total_error->SetName("grXsec_vs_energy_from_tof_no_bkg_total_error");
  grXsec_vs_energy_from_tof_no_bkg_total_error->SetTitle("grXsec_vs_energy_from_tof_no_bkg_total_error");
  for(int i=0;i<vec_tof.size();i++) {
  	//tof = vec_tof.at(i)*1e-3;
  	//energy = Parameters::GetEnergyFromTOF(flightPath, tof, tofoffset)*1000;  	
  	energy = vec_energy.at(i)/1e3;
  	energyError_minus = vec_energy_Error_minus.at(i)/1e3;
  	energyError_plus = vec_energy_Error_plus.at(i)/1e3;
  	xsec = vec_xsec_tof.at(i);
  	xsecError_minus = vec_xsec_tof_total_Error_minus.at(i);
    xsecError_plus = vec_xsec_tof_total_Error_plus.at(i);
    grXsec_vs_energy_from_tof_no_bkg_total_error->SetPoint(i, energy, xsec);	    
    grXsec_vs_energy_from_tof_no_bkg_total_error->SetPointError(i, energyError_minus, energyError_plus, xsecError_minus, xsecError_plus); 
    transCoeff = vec_trans_tof.at(i);
    transError_minus = vec_trans_tof_total_Error_minus.at(i);
    transError_plus = vec_trans_tof_total_Error_plus.at(i);
    grTrans_vs_energy_from_tof_no_bkg_total_error->SetPoint(i, energy, transCoeff);	    
    grTrans_vs_energy_from_tof_no_bkg_total_error->SetPointError(i, energyError_minus, energyError_plus, transError_minus, transError_plus);
  }
  fOutput->cd(); grXsec_vs_energy_from_tof_no_bkg_total_error->Write(); grXsec_vs_energy_from_tof_no_bkg_total_error->Write();
  
  // loop over linear energy bins (after full background subtraction)
  for(int i=0; i<hEneLinearBin_GAr->GetNbinsX(); i++) {
  	energy = hEneLinearBin_GAr->GetBinCenter(i+1);
  	if(energy<10000 || energy> 100000) continue;
  	binwidth = hEneLinearBin_GAr->GetBinWidth(i+1);
  	binLow = hEneLinearBin_GAr->GetBinLowEdge(i+1);
  	binHigh = binLow + binwidth;
  	transCoeff = 1.;
  	xsec = 9999;
  	larError = 0, garError = 0, xsecStatError = 0;
  	larCount = hEneLinearBin_LAr->GetBinContent(i+1);
    garCount = hEneLinearBin_GAr->GetBinContent(i+1);   
    larError = TMath::Sqrt(larCount)/larCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_LAr)*transCoeffError;       
    
  	larbkgCount = grlarbkgCount->Eval(energy) * binwidth * qbeamtot_lar;
  	garbkgCount = grgarbkgCount->Eval(energy) * binwidth * qbeamtot_gar;
  	if(garbkgCount<0) garbkgCount = 0; 
  	larCount_no_bkg = larCount - larbkgCount;
  	garCount_no_bkg = garCount - garbkgCount;	 
  	
  	hEneLinearBin_LAr_no_bkg->SetBinContent(i+1, larCount_no_bkg);
  	hEneLinearBin_GAr_no_bkg->SetBinContent(i+1, garCount_no_bkg);
  	
    if(garCount_no_bkg>0.) {
    	transCoeff = larCount_no_bkg*1.0/garCount_no_bkg*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_e_linearbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_linearbin->SetBinError(i+1, transCoeffError);
      xsec = (-1.0*log(transCoeff))/n_LAr; 
    }
    if(xsec!=9999){
      grXsec_vs_e_linearbin_no_bkg->SetPoint(i+1, energy, xsec);    
      grXsec_vs_e_linearbin_no_bkg->SetPointError(i+1, binwidth/2, binwidth/2, xsecStatError, xsecStatError); 
    }
    
         
  } 
  fOutput->cd(); 
  hTrans_vs_e_linearbin->Write();
  grXsec_vs_e_linearbin_no_bkg->Write();
  hEneLinearBin_LAr_no_bkg->Write();
  hEneLinearBin_GAr_no_bkg->Write();
  
  // loop over log energy bins (before background subtraction)
  for(int i=0; i<hXsec_vs_e_logbin->GetNbinsX(); i++) { 	  	
  	energy = hXsec_vs_e_logbin->GetBinCenter(i+1);
  	transCoeff = 1.;
  	xsec = 9999;
  	larCount = hEneLogBin_LAr->GetBinContent(i+1);
    garCount = hEneLogBin_GAr->GetBinContent(i+1); 
    larError = TMath::Sqrt(larCount)/larCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_LAr)*transCoeffError;     	  
       
    if(garCount>0.) {
    	transCoeff = larCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_e_logbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_logbin->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.02) {
      xsec = (-1.0*log(transCoeff))/n_LAr; 
    }
    else xsec = 9999;
    hXsec_vs_e_logbin->SetBinContent(i+1, xsec);
    hXsec_vs_e_logbin->SetBinError(i+1, xsecStatError);
  }
  fOutput->cd();
  hTrans_vs_e_logbin->Write();
  hXsec_vs_e_logbin->Write();
  
  // loop over log energy bins （after background subtraction）
  //std::vector<double> vec_energy;
  //std::vector<double> vec_energy_Error_plus;
  //std::vector<double> vec_energy_Error_minus;
  std::vector<double> vec_xsection;       
  std::vector<double> vec_xsection_convCorr;
  std::vector<double> vec_xsec_Error_minus;
  std::vector<double> vec_xsec_Error_plus;
  std::vector<double> vec_xsec_error_conv_minus;
  std::vector<double> vec_xsec_error_conv_plus;
  vec_energy.clear(); vec_energy_Error_minus.clear(); vec_energy_Error_plus.clear();
  
  for(int i=0; i<hXsec_vs_e_logbin_no_bkg->GetNbinsX(); i++) { 	 
    energy = hXsec_vs_e_logbin_no_bkg->GetBinCenter(i+1);
  	transCoeff = 0.;
  	xsec = 0;
  	larCount = hEneLogBin_LAr->GetBinContent(i+1);
    garCount = hEneLogBin_GAr->GetBinContent(i+1); 
    //larError = TMath::Sqrt(larCount)/larCount;
    //garError = TMath::Sqrt(garCount)/garCount;
    //transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    //xsecStatError = (1./n_LAr)*transCoeffError;  
    
    binwidth = hXsec_vs_e_logbin_no_bkg->GetBinWidth(i+1);
    binLow =  hXsec_vs_e_logbin_no_bkg->GetBinLowEdge(i+1);
  	binHigh = binLow + binwidth;
  	larbkgCount = grlarbkgCount->Eval(energy) * binwidth * (qbeamtot_lar);
  	larbkgCount_low = grlarbkgCount_low->Eval(energy) * binwidth * (qbeamtot_lar);
  	larbkgCount_high = grlarbkgCount_high->Eval(energy) * binwidth * (qbeamtot_lar);
  	garbkgCount = grgarbkgCount->Eval(energy) * binwidth * (qbeamtot_gar);
  	garbkgCount_low = grgarbkgCount_low->Eval(energy) * binwidth * (qbeamtot_gar);
  	garbkgCount_high = grgarbkgCount_high->Eval(energy) * binwidth * (qbeamtot_gar);
//  	// try upper bound
//  	double high_band = garbkgCount_high - garbkgCount;
//  	double low_band = garbkgCount - garbkgCount_low;
//  	garbkgCount = garbkgCount_high;
//  	garbkgCount_low = garbkgCount - low_band;
//  	garbkgCount_high = garbkgCount + high_band;
  	
  	
  	if(garbkgCount<0) garbkgCount = 0; 
  	larCount_no_bkg = larCount - larbkgCount;
  	garCount_no_bkg = garCount - garbkgCount;	
  	larCount_no_bkg = TMath::Max(0., larCount_no_bkg);	
  	garCount_no_bkg = TMath::Max(0., garCount_no_bkg);	
  	//cout<<energy<<", "<<larCount<<", "<<larbkgCount<<", "<<garCount<<", "<<garbkgCount<<endl; 
  	hEneLogBin_LAr_no_bkg->SetBinContent(i+1, larCount_no_bkg);  
    hEneLogBin_GAr_no_bkg->SetBinContent(i+1, garCount_no_bkg);  
    hEneLogBin_LAr_bkg->SetBinContent(i+1, larbkgCount);  
    hEneLogBin_GAr_bkg->SetBinContent(i+1, garbkgCount);  
 
    if(garCount_no_bkg>0.) {
    	transCoeff = larCount_no_bkg*1.0/garCount_no_bkg*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_e_logbin_no_bkg->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_logbin_no_bkg->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.0) {
      xsec = (-1.0*log(transCoeff))/n_LAr; 
      //if(energy>70e3&&energy<85e3) cout<<energy<<", "<<larCount/qbeamtot_lar*qbeamtot_gar<<", "<<larbkgCount/qbeamtot_lar*qbeamtot_gar<<", "<<garCount<<", "<<garbkgCount<<endl;
    }
    else xsec = 9999.;
    // Get statistical Error
    double statError = GetXsectionStatisticalErrors(larCount, larbkgCount, 
                                      garCount, garbkgCount, 
  	                                  qbeamtot_lar, qbeamtot_gar);
    // Get total error
  	std::vector<double> totalErrors = GetXsectionTotalErrors(larCount, larbkgCount, larbkgCount_low, larbkgCount_high,
                                                     garCount, garbkgCount, garbkgCount_low, garbkgCount_high,
  	                                                 qbeamtot_lar, qbeamtot_gar,
  	                                                 xsec, xsec, xsec, "conservative");
  	double xsecError_minus = totalErrors.at(0);
  	double xsecError_plus = totalErrors.at(1);
  	//cout<<xsec<<", "<<xsecError_minus/xsec<<", "<<xsecError_plus/xsec<<endl;
    hXsec_vs_e_logbin_no_bkg->SetBinContent(i+1, xsec);
    hXsec_vs_e_logbin_no_bkg->SetBinError(i+1, statError); 
    
    if(xsec<9999) {
      vec_energy.push_back(energy/1000);
      vec_energy_Error_minus.push_back(binwidth*1.0/2);
      vec_energy_Error_plus.push_back(binwidth*1.0/2);
      vec_xsection.push_back(xsec);
      vec_xsec_Error_minus.push_back(totalErrors.at(0));
      vec_xsec_Error_plus.push_back(totalErrors.at(1));
      // calculate xsec shift due to convolution
      double dE = binwidth/5;
      for(int j=0;j<6;j++) {
        xsec_endf += grENDF->Eval(binLow + j*dE);	
        xsec_endf_conv += grENDF_conv->Eval(binLow + j*dE);
      }
      xsec_endf /= 6;
      xsec_endf_conv /= 6;
      
      double xsec_shift = xsec_endf_conv - xsec_endf;
      vec_xsection_convCorr.push_back(xsec - xsec_shift );
      if(xsec_endf<xsec_endf_conv) {
      	vec_xsec_error_conv_minus.push_back(totalErrors.at(0) + TMath::Abs(xsec_shift));
        vec_xsec_error_conv_plus.push_back(totalErrors.at(1));
      }
      else {
        vec_xsec_error_conv_minus.push_back(totalErrors.at(0));
        vec_xsec_error_conv_plus.push_back(totalErrors.at(1) + TMath::Abs(xsec_shift));
      }
    }
  }
  // convert to TGraphAsymmErrors
	grXsec_vs_e_logbin_no_bkg = new TGraphAsymmErrors(vec_energy.size()); 
	grXsec_vs_e_logbin_no_bkg->SetName("xsec_vs_e_logbin_no_bkg"); 
	grXsec_vs_e_logbin_no_bkg->SetTitle("Cross-section (log bin)");
	grXsec_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("E [keV]");
	grXsec_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]"); 
	for(int i=0; i<vec_energy.size(); i++) {
	  grXsec_vs_e_logbin_no_bkg->SetPoint(i, vec_energy.at(i), vec_xsection.at(i));		
	  grXsec_vs_e_logbin_no_bkg->SetPointError(i, 0, 0, vec_xsec_Error_minus.at(i), vec_xsec_Error_plus.at(i));
	}
	
	// convert to TGraphAsymmErrors, add error due to convolution
	grXsec_vs_e_logbin_no_bkg_convError = new TGraphAsymmErrors(vec_energy.size()); 
	grXsec_vs_e_logbin_no_bkg_convError->SetName("xsec_vs_e_logbin_no_bkg_convError"); 
	grXsec_vs_e_logbin_no_bkg_convError->SetTitle("Cross-section (linear bin)");
	grXsec_vs_e_logbin_no_bkg_convError->GetXaxis()->SetTitle("E [keV]");
	grXsec_vs_e_logbin_no_bkg_convError->GetYaxis()->SetTitle("#sigma_{tot} [barn]"); 
	for(int i=0; i<vec_energy.size(); i++) {
	  grXsec_vs_e_logbin_no_bkg_convError->SetPoint(i, vec_energy.at(i), vec_xsection.at(i));		
	  grXsec_vs_e_logbin_no_bkg_convError->SetPointError(i, 0, 0, vec_xsec_error_conv_minus.at(i), vec_xsec_error_conv_plus.at(i));
	}
	
	// convert to TGraphAsymmErrors, correct systematic shift due to convolution
	grXsec_vs_e_logbin_no_bkg_convCorr = new TGraphAsymmErrors(vec_energy.size()); 
	grXsec_vs_e_logbin_no_bkg_convCorr->SetName("xsec_vs_e_logbin_no_bkg_convCorr"); 
	grXsec_vs_e_logbin_no_bkg_convCorr->SetTitle("Cross-section (linear bin)");
	grXsec_vs_e_logbin_no_bkg_convCorr->GetXaxis()->SetTitle("E [keV]");
	grXsec_vs_e_logbin_no_bkg_convCorr->GetYaxis()->SetTitle("#sigma_{tot} [barn]"); 
	for(int i=0; i<vec_energy.size(); i++) {
	  grXsec_vs_e_logbin_no_bkg_convCorr->SetPoint(i, vec_energy.at(i), vec_xsection_convCorr.at(i));		
	  grXsec_vs_e_logbin_no_bkg_convCorr->SetPointError(i, 0, 0, vec_xsec_Error_minus.at(i), vec_xsec_Error_plus.at(i));
	}
	
	
  fOutput->cd(); 
  hEneLogBin_LAr_no_bkg->Write();
  hEneLogBin_GAr_no_bkg->Write();
  hEneLogBin_LAr_bkg->Write();
  hEneLogBin_GAr_bkg->Write();
  hTrans_vs_e_logbin_no_bkg->Write();
  hXsec_vs_e_logbin_no_bkg->Write();  
  grXsec_vs_e_logbin_no_bkg->Write();
  
   
}

void Draw() {
	
	TCanvas *c[20];
  TLegend *l[20];
  int ir= 0;
  

  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  hQbeam->Draw();
	
	/////////////////////////// Draw TOF spectra from files //////////////////////////
  
	ir++; //c1
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();	   c[ir]->SetLogx(); c[ir]->SetLogy();  
  hTof_GAr->Scale(1.0/qbeamtot_gar);
  hTof_GAr->SetLineColor(4);
  hTof_GAr->SetMarkerStyle(20);
  hTof_GAr->SetMarkerColor(4);  
  hTof_LAr->Scale(1.0/qbeamtot_lar);
  hTof_LAr->SetLineColor(2);
  hTof_LAr->SetMarkerStyle(20);
  hTof_LAr->SetMarkerColor(2);  
  hTof_GAr->GetYaxis()->SetTitle("events/qbeam/200ns");
  hTof_GAr->Draw("HIST"); 
  hTof_LAr->Draw("HISTsame");
  hTof_LAr_bkg->Scale(1.0/qbeamtot_lar);
  hTof_LAr_bkg->Draw("HISTsame");
  hTof_GAr_bkg->Scale(1.0/qbeamtot_gar);
  hTof_GAr_bkg->Draw("HISTsame");
//  TF1* f = new TF1("f", "-0.008*(x-24000)+11.5", 15000, 24000);    
//  f->Draw("same"); 
	l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(hTof_GAr,"GAr-fill","l");
  l[ir]->AddEntry(hTof_LAr,"LAr-fill","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c1_TOF_spectra.png");
  hTof_GAr->Write();
  hTof_LAr->Write();
  
  /////////////////////////// Draw Tranmission VS TOF (linear bin) //////////////////////////

	ir++; //c2
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx();   
  hTrans_vs_tof->SetLineColor(2);
  hTrans_vs_tof->SetMarkerStyle(20);
  hTrans_vs_tof->SetMarkerColor(2);
  hTrans_vs_tof->GetYaxis()->SetRangeUser(0,1);
  //hTrans_vs_tof->Draw("HIST");
  hTrans_vs_tof_no_bkg->GetXaxis()->SetTitle("TOF (ns)");
  hTrans_vs_tof_no_bkg->GetYaxis()->SetTitle("Transmission");
  hTrans_vs_tof_no_bkg->SetLineColor(1);
  hTrans_vs_tof_no_bkg->SetMarkerStyle(20);
  hTrans_vs_tof_no_bkg->SetMarkerColor(1);
  hTrans_vs_tof_no_bkg->GetYaxis()->SetRangeUser(0,1);
  hTrans_vs_tof_no_bkg->Draw("ep");
  
  double tof = 0.;
  double t = 0.;
  double e = 0.;
  double xsec = 0.;
  for(int i=0;i<hTrans_vs_tof_ENDF->GetNbinsX();i++) {
    tof = hTrans_vs_tof_ENDF->GetBinCenter(i+1);
    e = Parameters::GetEnergyFromTOF(flightPath, tof*1e-3, tofoffset)*1000;
    //ENDF
    xsec = grENDF->Eval(e);
    t = exp(-1.0*xsec*n_LAr);
    hTrans_vs_tof_ENDF->SetBinContent(i+1, t);
    //ENDF_conv (smeared)
    if(e>1e4 && e<1e6) {
    	xsec = grENDF_conv->Eval(e);
      t = exp(-1.0*xsec*n_LAr);
      hTrans_vs_tof_ENDF_conv->SetBinContent(i+1, t);
    }
    
    //Winters
    if(e>5e3 && e<2e6) {
    	xsec = grWinters->Eval(e);
      t = exp(-1.0*xsec*n_LAr);
      hTrans_vs_tof_Winters->SetBinContent(i+1, t);
    }
    
  }
  hTrans_vs_tof_ENDF->SetLineColor(3);
  hTrans_vs_tof_ENDF->Draw("HISTsame");
  hTrans_vs_tof_ENDF_conv->SetLineColor(4);
  hTrans_vs_tof_ENDF_conv->Draw("HISTsame");
  hTrans_vs_tof_Winters->SetLineColor(6);
  hTrans_vs_tof_Winters->Draw("HISTsame");
  
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  //l[ir]->AddEntry(hTrans_vs_tof,"ARTIE w/ bkg","l");
  l[ir]->AddEntry(hTrans_vs_tof_no_bkg,"ARTIE w/o bkg","l");
  l[ir]->AddEntry(hTrans_vs_tof_ENDF,"ENDF","l");
  l[ir]->AddEntry(hTrans_vs_tof_ENDF_conv,"ENDF smeared","l");
  l[ir]->AddEntry(hTrans_vs_tof_Winters,"EXFOR","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c2_Transmission_vs_TOF.png");
  
  /////////////////////////// Draw cross-section VS TOF (linear bin) //////////////////////////
  ir++; //c3
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx(); c[ir]->SetLogy();  
  grWinters->SetMarkerStyle(25);
  grXsec_vs_tof->SetTitle("Cross section VS TOF");
  grXsec_vs_tof->SetLineColor(4);
  grXsec_vs_tof->SetMarkerStyle(20);
  grXsec_vs_tof->SetMarkerColor(4);  
  grXsec_vs_tof->GetXaxis()->SetRangeUser(0,1e7);
  grXsec_vs_tof->GetYaxis()->SetRangeUser(0.01,10);
  grXsec_vs_tof->Draw("AP");
  grXsec_vs_tof_no_bkg->SetLineColor(2);
  grXsec_vs_tof_no_bkg->SetMarkerStyle(20);
  grXsec_vs_tof_no_bkg->SetMarkerColor(2);  
  grXsec_vs_tof_no_bkg->Draw("PEsame");
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(grXsec_vs_tof,"Before bkg subtraction","l");
  l[ir]->AddEntry(grXsec_vs_tof_no_bkg,"After bkg subtraction","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c3_Xsection_vs_TOF.png");
  
  
  ///////////////////////////// Draw energy spectra (log bin) ///////////////////////////////
  ir++;  //c4
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx(); c[ir]->SetLogy();   
	
  hEneLogBin_GAr->SetLineColor(4);
  hEneLogBin_GAr->Draw("hist");
  hEneLogBin_LAr->Scale(1.0*qbeamtot_gar/qbeamtot_lar);  
  hEneLogBin_LAr->SetLineColor(2);
  hEneLogBin_LAr->Draw("histsame"); 
  hEneLogBin_GAr_bkg->SetLineColor(4);
  hEneLogBin_GAr_bkg->SetLineStyle(3);
  hEneLogBin_GAr_bkg->Draw("histsame");
  hEneLogBin_LAr_bkg->SetLineColor(2);
  hEneLogBin_LAr_bkg->SetLineStyle(3);
  hEneLogBin_LAr_bkg->Scale(1.0*qbeamtot_gar/qbeamtot_lar);
  hEneLogBin_LAr_bkg->Draw("histsame");
  hEneLogBin_LAr_no_bkg->Scale(1.0*qbeamtot_gar/qbeamtot_lar);  
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(hEneLogBin_GAr,"GAr","l");
  l[ir]->AddEntry(hEneLogBin_LAr,"LAr","l");
  l[ir]->AddEntry(hEneLogBin_GAr_bkg,"GAr_bkg","l");
  l[ir]->AddEntry(hEneLogBin_LAr_bkg,"LAr_bkg","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c4_Energy_Spectra.png");
  hEneLogBin_GAr->Write();
  hEneLogBin_LAr->Write();
 
  ////////////////////////// Draw tranmission vs energy (linear bin) ///////////////////////////////////////
	ir++; //c5
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx();
  hTrans_vs_e_linearbin->SetLineColor(4);
  hTrans_vs_e_linearbin->SetMarkerStyle(20);
  hTrans_vs_e_linearbin->SetMarkerColor(4);
  hTrans_vs_e_linearbin->Draw("hist");
  fOutput->cd(); c[ir]->Write();
  
//	////////////////////////// Draw transmission vs energy, logbin //////////////////////////////////////////
//	ir++; //c6
//  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
//  c[ir]->cd();
//  hTrans_vs_e_logbin->SetLineColor(4);
//  hTrans_vs_e_logbin->SetMarkerStyle(20);
//  hTrans_vs_e_logbin->SetMarkerColor(4);
//  hTrans_vs_e_logbin->Draw("hist");
//  fOutput->cd(); c[ir]->Write(); 
  
  /////////////////////////// Draw Transmission VS energy (converted from TOF) //////////////////////////
  ir++; //c6
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();
  
  grTrans_vs_energy_from_tof_no_bkg_total_error->SetLineColor(1);
  grTrans_vs_energy_from_tof_no_bkg_total_error->SetMarkerStyle(20);
  grTrans_vs_energy_from_tof_no_bkg_total_error->SetMarkerColor(1);
  grTrans_vs_energy_from_tof_no_bkg_total_error->GetXaxis()->SetRangeUser(0,200);
  grTrans_vs_energy_from_tof_no_bkg_total_error->GetYaxis()->SetRangeUser(0,1);
  grTrans_vs_energy_from_tof_no_bkg_total_error->Draw("eap");
  
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  //l[ir]->AddEntry(hTrans_vs_tof,"ARTIE w/ bkg","l");
  l[ir]->AddEntry(grTrans_vs_energy_from_tof_no_bkg_total_error,"ARTIE","p");
  //l[ir]->AddEntry(hTrans_vs_tof_ENDF,"ENDF","l");
  l[ir]->AddEntry(hTrans_vs_tof_ENDF_conv,"ENDF smeared","l");
  l[ir]->AddEntry(hTrans_vs_tof_Winters,"EXFOR","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c2_Transmission_vs_TOF.png");
  
  /////////////////////////// Draw cross-section VS energy (converted from TOF) //////////////////////////
  ir++; //c7
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();
  c[ir]->SetLogy();  
  TGaxis::SetMaxDigits(3);
  grENDF_scaleX->SetTitle("");
  grENDF_scaleX->GetXaxis()->SetTitle("E (keV)");
  grENDF_scaleX->GetXaxis()->SetNdivisions(505);
  grENDF_scaleX->GetXaxis()->SetRangeUser(30, 70);
  grENDF_scaleX->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  //grENDF_scaleX->GetYaxis()->SetRangeUser(-0.04, 0.6);
  grENDF_scaleX->GetYaxis()->SetRangeUser(4e-3, 6);
  grENDF_scaleX->SetLineWidth(2);
  grENDF_scaleX->SetLineStyle(2);
  grENDF_scaleX->SetLineColor(4);
  grENDF_scaleX->DrawClone("al");
  grENDF_conv_scaleX->SetLineWidth(2);
  grENDF_conv_scaleX->SetLineStyle(1);
  grENDF_conv_scaleX->SetLineColor(4);
  grENDF_conv_scaleX->Draw("lsame");
  grWinters_scaleX->SetLineWidth(2);
  grWinters_scaleX->SetLineStyle(2);
  grWinters_scaleX->SetLineColor(2);
  grWinters_scaleX->Draw("lsame");
  
  grXsec_vs_energy_from_tof_no_bkg_total_error->SetFillColor(kGray);
  grXsec_vs_energy_from_tof_no_bkg_total_error->Draw("PZsame 2");
  
  grXsec_vs_energy_from_tof_no_bkg->SetLineColor(1);
  grXsec_vs_energy_from_tof_no_bkg->SetMarkerStyle(20);
  grXsec_vs_energy_from_tof_no_bkg->SetMarkerSize(1.0);
  grXsec_vs_energy_from_tof_no_bkg->SetMarkerColor(1);
  grXsec_vs_energy_from_tof_no_bkg->SetFillColor(kGreen-3);
  //grXsec_vs_energy_from_tof_no_bkg->Draw("PZsame E3");
  grXsec_vs_energy_from_tof_no_bkg->Draw("PZSame");  
  
 
  grENDF_scaleX->DrawClone("lsame");
  grENDF_conv_scaleX->Draw("lsame");
  grWinters_scaleX->Draw("lsame");
  
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF_scaleX,"ENDF unsmeared","l");
  l[ir]->AddEntry(grENDF_conv_scaleX,"ENDF smeared","l");
  l[ir]->AddEntry(grWinters_scaleX,"EXFOR","l");
  l[ir]->AddEntry(grXsec_vs_energy_from_tof_no_bkg,"ARTIE","p");
  //l[ir]->AddEntry(grXsec_vs_energy_from_tof_no_bkg_total_error,"Total Error","f");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  
  /////////////////////////// Draw cross-section VS energy after bkg subtraction (linear bin) //////////////////////////
  ir++; //c8
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();
  //c[ir]->SetLogy();  
  
  grXsec_vs_e_linearbin_no_bkg->GetXaxis()->SetTitle("Kinetic Energy (eV)");
  grXsec_vs_e_linearbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  grXsec_vs_e_linearbin_no_bkg->SetLineColor(4);
  grXsec_vs_e_linearbin_no_bkg->SetLineStyle(1);
  grXsec_vs_e_linearbin_no_bkg->SetMarkerStyle(20);
  grXsec_vs_e_linearbin_no_bkg->SetMarkerColor(4);
  grXsec_vs_e_linearbin_no_bkg->SetFillColor(kGray);
  grENDF->SetTitle("Cross-section after bkg subtraction (linear bin)");
  grENDF->GetXaxis()->SetRangeUser(0, 80000);
  grENDF->GetYaxis()->SetRangeUser(0, 0.6);
  grENDF->DrawClone("al");
  grWinters->Draw("Psame");
  grXsec_vs_e_linearbin_no_bkg->Draw("Psame E3");
  grXsec_vs_e_linearbin_no_bkg->Draw("Psame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(grXsec_vs_e_linearbin_no_bkg,"ARTIE data","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();  
  
	/////////////////////////// Draw cross-section VS energy before bkg subtraction (log bin) //////////////////////////
	ir++;  //c9
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();
  //c[ir]->SetLogy();  
  hXsec_vs_e_logbin->SetLineColor(4);
  hXsec_vs_e_logbin->SetMarkerStyle(20);
  hXsec_vs_e_logbin->SetMarkerColor(4);
  hXsec_vs_e_logbin->SetFillColor(kGray);
  grENDF->SetTitle("Before bkg subtraction (log bin)");
  grENDF->GetXaxis()->SetRangeUser(0, 80000);
  grENDF->GetYaxis()->SetRangeUser(0, 0.6);
  grENDF->DrawClone("al");
  grWinters->Draw("psame");
  hXsec_vs_e_logbin->Draw("PEsame 3");
  hXsec_vs_e_logbin->Draw("PEsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(hXsec_vs_e_logbin,"ARTIE data","l");
  l[ir]->Draw("same");  
  fOutput->cd(); c[ir]->Write();
  
  /////////////////////////// Draw cross-section VS energy after bkg subtraction (log bin) //////////////////////////
	ir++;  //c10
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogy();  
  //TGaxis::SetMaxDigits(3);
  hXsec_vs_e_logbin_no_bkg->SetLineColor(4);
  hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  //hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(1);
  hXsec_vs_e_logbin_no_bkg->SetMarkerColor(4);
  hXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  TGaxis::SetMaxDigits(3);
  grENDF_scaleX->SetTitle("");
  grENDF_scaleX->GetXaxis()->SetTitle("E (keV)");
  grENDF_scaleX->GetXaxis()->SetNdivisions(505);
  grENDF_scaleX->GetXaxis()->SetRangeUser(30, 70);
  grENDF_scaleX->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  //grENDF_scaleX->GetYaxis()->SetRangeUser(-0.04, 0.6);
  grENDF_scaleX->GetYaxis()->SetRangeUser(4e-3, 6);
  grENDF_scaleX->SetLineWidth(2);
  grENDF_scaleX->SetLineStyle(2);
  grENDF_scaleX->SetLineColor(4);
  grENDF_scaleX->DrawClone("al");
  grENDF_conv_scaleX->SetLineWidth(2);
  grENDF_conv_scaleX->SetLineStyle(1);
  grENDF_conv_scaleX->SetLineColor(4);
  grENDF_conv_scaleX->Draw("lsame");
  grWinters_scaleX->SetLineWidth(2);
  grWinters_scaleX->SetLineStyle(2);
  grWinters_scaleX->SetLineColor(2);
  grWinters_scaleX->Draw("lsame");
  grXsec_vs_e_logbin_no_bkg->SetLineColor(1);
  grXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  grXsec_vs_e_logbin_no_bkg->SetMarkerSize(1.0);
  grXsec_vs_e_logbin_no_bkg->SetMarkerColor(1);
  grXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  grXsec_vs_e_logbin_no_bkg->Draw("PZsame");
  grXsec_vs_e_logbin_no_bkg->Draw("PZsame");
  l[ir] = new TLegend(0.3,0.65,0.65,0.85);
  l[ir]->AddEntry(grENDF_scaleX,"ENDF (database)","l");
  l[ir]->AddEntry(grENDF_conv_scaleX,"ENDF smeared","l");
  l[ir]->AddEntry(grWinters_scaleX,"EXFOR","l");
  l[ir]->AddEntry(grXsec_vs_e_logbin_no_bkg,"ARTIE","p");
  l[ir]->Draw("same");  
  fOutput->cd(); c[ir]->Write();
  
  /////////////////////////// Draw cross-section VS energy after bkg subtraction (log bin) //////////////////////////
	ir++;  //c11
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogy();  
  //TGaxis::SetMaxDigits(3);
  hXsec_vs_e_logbin_no_bkg->SetLineColor(4);
  hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  //hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(1);
  hXsec_vs_e_logbin_no_bkg->SetMarkerColor(4);
  hXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  TGaxis::SetMaxDigits(3);
  grENDF_conv_scaleX->SetTitle("");
  grENDF_conv_scaleX->GetXaxis()->SetTitle("E (keV)");
  grENDF_conv_scaleX->GetXaxis()->SetNdivisions(505);
  grENDF_conv_scaleX->GetXaxis()->SetRangeUser(30, 70);
  grENDF_conv_scaleX->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  //grENDF_scaleX->GetYaxis()->SetRangeUser(-0.04, 0.6);
  grENDF_conv_scaleX->GetYaxis()->SetRangeUser(4e-3, 6);
//  grENDF_scaleX->SetLineWidth(2);
//  grENDF_scaleX->SetLineStyle(1);
//  grENDF_scaleX->SetLineColor(4);
//  grENDF_scaleX->DrawClone("al");
  grENDF_conv_scaleX->SetLineWidth(2);
  grENDF_conv_scaleX->SetLineStyle(1);
  grENDF_conv_scaleX->SetLineColor(4);
  grENDF_conv_scaleX->DrawClone("al");
  grWinters_scaleX->SetLineWidth(2);
  grWinters_scaleX->SetLineStyle(2);
  grWinters_scaleX->SetLineColor(2);
  grWinters_scaleX->Draw("lsame");
  grXsec_vs_e_logbin_no_bkg->SetLineColor(1);
  grXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  grXsec_vs_e_logbin_no_bkg->SetMarkerSize(1.0);
  grXsec_vs_e_logbin_no_bkg->SetMarkerColor(1);
  grXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  grXsec_vs_e_logbin_no_bkg->Draw("PZsame");
  grXsec_vs_e_logbin_no_bkg->Draw("PZsame");
  l[ir] = new TLegend(0.3,0.65,0.65,0.85);
  //l[ir]->AddEntry(grENDF_scaleX,"ENDF (database)","l");
  l[ir]->AddEntry(grENDF_conv_scaleX,"ENDF smeared","l");
  l[ir]->AddEntry(grWinters_scaleX,"EXFOR","l");
  l[ir]->AddEntry(grXsec_vs_e_logbin_no_bkg_convError,"ARTIE","p");
  l[ir]->Draw("same");  
  fOutput->cd(); c[ir]->Write();
  
  /////////////////////////// Draw cross-section VS energy after bkg subtraction (log bin) //////////////////////////
	ir++;  //c12
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogy();  
  //TGaxis::SetMaxDigits(3);
  hXsec_vs_e_logbin_no_bkg->SetLineColor(4);
  hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  //hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(1);
  hXsec_vs_e_logbin_no_bkg->SetMarkerColor(4);
  hXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  TGaxis::SetMaxDigits(3);
  grENDF_scaleX->SetTitle("");
  grENDF_scaleX->GetXaxis()->SetTitle("E (keV)");
  grENDF_scaleX->GetXaxis()->SetNdivisions(505);
  grENDF_scaleX->GetXaxis()->SetRangeUser(30, 70);
  grENDF_scaleX->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  //grENDF_scaleX->GetYaxis()->SetRangeUser(-0.04, 0.6);
  grENDF_scaleX->GetYaxis()->SetRangeUser(4e-3, 6);
  grENDF_scaleX->SetLineWidth(2);
  grENDF_scaleX->SetLineStyle(2);
  grENDF_scaleX->SetLineColor(4);
  grENDF_scaleX->DrawClone("al");
  grENDF_conv_scaleX->SetLineWidth(2);
  grENDF_conv_scaleX->SetLineStyle(1);
  grENDF_conv_scaleX->SetLineColor(4);
  grENDF_conv_scaleX->Draw("lsame");
  grWinters_scaleX->SetLineWidth(2);
  grWinters_scaleX->SetLineStyle(2);
  grWinters_scaleX->SetLineColor(2);
  grWinters_scaleX->Draw("lsame");

  grXsec_vs_e_logbin_no_bkg_convError->SetLineColor(1);
  grXsec_vs_e_logbin_no_bkg_convError->SetMarkerStyle(20);
  grXsec_vs_e_logbin_no_bkg_convError->SetMarkerSize(1.0);
  grXsec_vs_e_logbin_no_bkg_convError->SetMarkerColor(1);
  grXsec_vs_e_logbin_no_bkg_convError->SetFillColor(kMagenta);
  grXsec_vs_e_logbin_no_bkg_convError->Draw("PZsame E3");
  
  grXsec_vs_e_logbin_no_bkg->SetLineColor(1);
  grXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  grXsec_vs_e_logbin_no_bkg->SetMarkerSize(1.0);
  grXsec_vs_e_logbin_no_bkg->SetMarkerColor(1);
  grXsec_vs_e_logbin_no_bkg->SetFillColor(kGreen-3);
  grXsec_vs_e_logbin_no_bkg->Draw("PZsame E3");
  
  grXsec_vs_e_logbin_no_bkg_convError->Draw("PZsame");
  
  grENDF_scaleX->Draw("lsame");
  
  l[ir] = new TLegend(0.3,0.65,0.65,0.85);
  l[ir]->AddEntry(grENDF_scaleX,"ENDF unsmeared","l");
  l[ir]->AddEntry(grENDF_conv_scaleX,"ENDF smeared","l");
  l[ir]->AddEntry(grWinters_scaleX,"EXFOR","l");
  l[ir]->AddEntry(grXsec_vs_e_logbin_no_bkg,"ARTIE measured","pf");
  l[ir]->AddEntry(grXsec_vs_e_logbin_no_bkg_convError,"ARTIE extended error","f");
  l[ir]->Draw("same");  
  fOutput->cd(); c[ir]->Write();
  
  
  
   /////////////////////////// Draw cross-section VS energy after bkg subtraction (log bin) //////////////////////////
	ir++;  //c13
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogy();  
  //TGaxis::SetMaxDigits(3);
  hXsec_vs_e_logbin_no_bkg->SetLineColor(4);
  hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  //hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(1);
  hXsec_vs_e_logbin_no_bkg->SetMarkerColor(4);
  hXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  TGaxis::SetMaxDigits(3);
  grENDF_scaleX->SetTitle("");
  grENDF_scaleX->GetXaxis()->SetTitle("E (keV)");
  grENDF_scaleX->GetXaxis()->SetNdivisions(505);
  grENDF_conv_scaleX->GetXaxis()->SetRangeUser(30, 70);
  grENDF_scaleX->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  //grENDF_scaleX->GetYaxis()->SetRangeUser(-0.04, 0.6);
  grENDF_scaleX->GetYaxis()->SetRangeUser(4e-3, 6);
  grENDF_scaleX->SetLineWidth(2);
  grENDF_scaleX->SetLineStyle(2);
  grENDF_scaleX->SetLineColor(4);
  grENDF_scaleX->DrawClone("al");
//  grENDF_conv_scaleX->SetLineWidth(2);
//  grENDF_conv_scaleX->SetLineStyle(1);
//  grENDF_conv_scaleX->SetLineColor(4);
//  grENDF_conv_scaleX->Draw("lsame");
//  grWinters_scaleX->SetLineWidth(2);
//  grWinters_scaleX->SetLineStyle(2);
//  grWinters_scaleX->SetLineColor(2);
//  grWinters_scaleX->Draw("lsame");
//  grXsec_vs_e_logbin_no_bkg->SetLineColor(1);
//  grXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
//  grXsec_vs_e_logbin_no_bkg->SetMarkerSize(1.0);
//  grXsec_vs_e_logbin_no_bkg->SetMarkerColor(1);
//  //grXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
//  grXsec_vs_e_logbin_no_bkg->Draw("PZsame");

  grXsec_vs_e_logbin_no_bkg_convCorr->SetLineColor(1);     
  grXsec_vs_e_logbin_no_bkg_convCorr->SetLineStyle(2);     
  grXsec_vs_e_logbin_no_bkg_convCorr->SetMarkerStyle(20);
  grXsec_vs_e_logbin_no_bkg_convCorr->SetMarkerSize(1.0);
  grXsec_vs_e_logbin_no_bkg_convCorr->SetMarkerColor(1);
  grXsec_vs_e_logbin_no_bkg_convCorr->SetFillColor(kMagenta);
  grXsec_vs_e_logbin_no_bkg_convCorr->Draw("lZsame 3");
  grXsec_vs_e_logbin_no_bkg_convCorr->Draw("lXsame");
  //grXsec_vs_e_logbin_no_bkg->Draw("PZsame");
  l[ir] = new TLegend(0.3,0.65,0.65,0.85);
  l[ir]->AddEntry(grENDF_scaleX,"ENDF unsmeared","l");
  //l[ir]->AddEntry(grENDF_conv_scaleX,"ENDF smeared","l");
  //l[ir]->AddEntry(grWinters_scaleX,"EXFOR","l");
  //l[ir]->AddEntry(grXsec_vs_e_logbin_no_bkg,"ARTIE measured","p");
  //l[ir]->AddEntry(grXsec_vs_e_logbin_no_bkg_convCorr,"ARTIE corrected","lf");
  l[ir]->Draw("same");  
  fOutput->cd(); c[ir]->Write();
  
  
}

double GetXsectionStatisticalErrors(double larCount, double larBkg, 
	                                 double garCount, double garBkg, 
                                   double larQbeam, double garQbeam) {

  double larError_rel = sqrt(larCount)/(larCount-larBkg);
  double garError_rel = sqrt(garCount)/(garCount-garBkg);
  double larbkgError_rel = sqrt(larBkg)/(larCount-larBkg);
  double garbkgError_rel = sqrt(garBkg)/(garCount-garBkg);
  double larQbeamError_rel = sqrt(larQbeam)/larQbeam;
  double garQbeamError_rel = sqrt(garQbeam)/garQbeam;
  double statError_transmission_rel = sqrt(TMath::Power(larError_rel, 2) 
  	                                        + TMath::Power(garError_rel, 2) 
                                            + TMath::Power(larbkgError_rel, 2) 
                                            + TMath::Power(garbkgError_rel, 2) 
                                            + TMath::Power(larQbeamError_rel, 2) 
                                            + TMath::Power(garQbeamError_rel, 2)
                                          );
  double statError_xsection_abs = 1.0/n_LAr * statError_transmission_rel;
  
  return statError_xsection_abs;
}

std::vector<double> GetXsectionSystematicErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option) {
  double larbkgError_rel = sqrt(larBkg)/(larCount-larBkg);
  double garbkgError_rel = sqrt(garBkg)/(garCount-garBkg);
  double larbkgError_minus_rel, larbkgError_plus_rel, garbkgError_minus_rel, garbkgError_plus_rel;
  double sysError_transmission_minus_rel, sysError_transmission_plus_rel;
  double sysError_xsection_bkg_minus_abs, sysError_xsection_bkg_plus_abs;
  double sysError_xsection_minus_abs, sysError_xsection_plus_abs;
  if(option=="normal") {
  	larbkgError_minus_rel = (larBkg-larBkg_low)/(larCount-larBkg);
    larbkgError_plus_rel = (larBkg_high-larBkg)/(larCount-larBkg); 
    garbkgError_minus_rel = (garBkg-garBkg_low)/(garCount-garBkg);
    garbkgError_plus_rel = (garBkg_high-garBkg)/(garCount-garBkg);	
    
  	sysError_transmission_minus_rel = sqrt(TMath::Power(larbkgError_plus_rel, 2) 
    	                                      + TMath::Power(garbkgError_minus_rel, 2) 
                                          );
    sysError_transmission_plus_rel = sqrt(TMath::Power(larbkgError_minus_rel, 2) 
                                           	+ TMath::Power(garbkgError_plus_rel, 2)
                                          );
    // calculate systematic error due to background modeling
    sysError_xsection_bkg_minus_abs = 1.0/n_LAr * sysError_transmission_plus_rel; //anti-correlated
    sysError_xsection_bkg_plus_abs = 1.0/n_LAr * sysError_transmission_minus_rel; // anti-correlated
  
    // get systematic errors from the Parameter.C
    sysError_xsection_minus_abs = Parameters::GetSystematicError_minus()*xsec;
    sysError_xsection_plus_abs = Parameters::GetSystematicError_plus()*xsec;
    	
    // calculate total systematic errors
    sysError_xsection_minus_abs = sqrt(TMath::Power(sysError_xsection_bkg_minus_abs, 2) + TMath::Power(sysError_xsection_minus_abs, 2));
    sysError_xsection_plus_abs = sqrt(TMath::Power(sysError_xsection_bkg_plus_abs, 2) + TMath::Power(sysError_xsection_plus_abs, 2));
  }  
  
  else if(option=="conservative") {
  	// get systematic errors due to background modeling
    double sysError_xsection_bkg_minus_abs = xsec - xsec_low;
    double sysError_xsection_bkg_plus_abs = xsec_high - xsec;
  
    // get systematic errors from the Parameter.C
    sysError_xsection_minus_abs = Parameters::GetSystematicError_minus()*xsec;
    sysError_xsection_plus_abs = Parameters::GetSystematicError_plus()*xsec;
    	
    // calculate total systematic errors
    sysError_xsection_minus_abs = sqrt(TMath::Power(sysError_xsection_bkg_minus_abs, 2) + TMath::Power(sysError_xsection_minus_abs, 2));
    sysError_xsection_plus_abs = sqrt(TMath::Power(sysError_xsection_bkg_plus_abs, 2) + TMath::Power(sysError_xsection_plus_abs, 2));
  }  
  else cout<<"Error in GetXsectionSystematicErrors(): Wrong option for error calculation!"<<endl;
  std::vector<double> sysErrors = {sysError_xsection_minus_abs, sysError_xsection_plus_abs};
  return sysErrors;
                                 	
}

std::vector<double> GetXsectionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option) {
  option = "normal";
/*  double larQbeamError_rel = sqrt(larQbeam)/larQbeam;
  double garQbeamError_rel = sqrt(garQbeam)/garQbeam;
  double larError_rel = sqrt(larCount)/(larCount-larBkg);
  double garError_rel = sqrt(garCount)/(garCount-garBkg);
  double larbkgError_rel = sqrt(larBkg)/(larCount-larBkg);
  double garbkgError_rel = sqrt(garBkg)/(garCount-garBkg);
  double larbkgError_minus_rel, larbkgError_plus_rel, garbkgError_minus_rel, garbkgError_plus_rel;
  double statError_transmission_minus_rel, statError_transmission_plus_rel;
  double statError_xsection_minus_abs, statError_xsection_plus_abs;
  double sysError_xsection_minus_abs, sysError_xsection_plus_abs; //separately calculated. 
  double totalError_xsection_minus_abs, totalError_xsection_plus_abs;
  if(option=="normal") {
    larbkgError_minus_rel = (larBkg-larBkg_low)/(larCount-larBkg);
    larbkgError_plus_rel = (larBkg_high-larBkg)/(larCount-larBkg); 
    garbkgError_minus_rel = (garBkg-garBkg_low)/(garCount-garBkg);
    garbkgError_plus_rel = (garBkg_high-garBkg)/(garCount-garBkg);	
    statError_transmission_minus_rel = sqrt(TMath::Power(larError_rel, 2) 
    	                                      + TMath::Power(garError_rel, 2) 
    	                                      + TMath::Power(larbkgError_plus_rel, 2) 
    	                                      + TMath::Power(garbkgError_minus_rel, 2) 
                                            + TMath::Power(larQbeamError_rel, 2) 
                                            + TMath::Power(garQbeamError_rel, 2)
                                          );
    statError_transmission_plus_rel = sqrt(TMath::Power(larError_rel, 2) 
    	                                      + TMath::Power(garError_rel, 2)
                                            + TMath::Power(larbkgError_minus_rel, 2) 
                                           	+ TMath::Power(garbkgError_plus_rel, 2)
                                            + TMath::Power(larQbeamError_rel, 2) 
                                            + TMath::Power(garQbeamError_rel, 2)
                                          );
    statError_xsection_minus_abs = 1.0/n_LAr * statError_transmission_plus_rel; //anti-correlated
    statError_xsection_plus_abs = 1.0/n_LAr * statError_transmission_minus_rel; // anti-correlated
    
    // calculate systematic error due to background modeling
    
    
    // get systematic errors from the Parameter.C
    sysError_xsection_minus_abs = Parameters::GetSystematicError_minus()*xsec;
    sysError_xsection_plus_abs = Parameters::GetSystematicError_plus()*xsec;
    // calculate total error
    totalError_xsection_minus_abs = sqrt(TMath::Power(statError_xsection_minus_abs, 2) 
                                        + TMath::Power(sysError_xsection_minus_abs, 2)
                                        );
    totalError_xsection_plus_abs = sqrt(TMath::Power(statError_xsection_plus_abs, 2) 
                                         + TMath::Power(sysError_xsection_plus_abs, 2)
                                         );
  }
  else if(option=="conservative") {
    statError_transmission_minus_rel = sqrt(TMath::Power(larError_rel, 2) 
    	                                    + TMath::Power(garError_rel, 2) 
    	                                    + TMath::Power(larbkgError_rel, 2)
    	                                    + TMath::Power(garbkgError_rel ,2) 
    	                                    + TMath::Power(larQbeamError_rel, 2) 
    	                                    + TMath::Power(garQbeamError_rel,2)
    	                                   );
    statError_transmission_plus_rel = statError_transmission_minus_rel;
    statError_xsection_minus_abs = 1.0/n_LAr * statError_transmission_plus_rel;
    statError_xsection_plus_abs = statError_xsection_minus_abs;
    // get systematic errors from the Parameter.C
    sysError_xsection_minus_abs = Parameters::GetSystematicError_minus()*xsec;
    sysError_xsection_plus_abs = Parameters::GetSystematicError_plus()*xsec;
    // get systematic errors due to gaseous argon background fluctuation
    double sysError_xsection_bkg_minus_abs = xsec-xsec_low;
    double sysError_xsection_bkg_plus_abs = xsec_high-xsec;
    totalError_xsection_minus_abs = sqrt(TMath::Power(statError_xsection_minus_abs, 2)
                                          + TMath::Power(sysError_xsection_minus_abs, 2)
                                          + TMath::Power(sysError_xsection_bkg_minus_abs, 2)
                                      );
    totalError_xsection_plus_abs = sqrt(TMath::Power(statError_xsection_plus_abs, 2) 
                                         + TMath::Power(sysError_xsection_plus_abs, 2)
                                         + TMath::Power(sysError_xsection_bkg_plus_abs, 2)
                                       );
  }
  else cout<<"Error in GetXsectionTotalErrors(): Wrong option for error calculation!"<<endl;*/
  double statError = GetXsectionStatisticalErrors(larCount, larBkg, 
	                                 garCount, garBkg, 
                                   larQbeam, garQbeam);
  
  std::vector<double> sysErrors = GetXsectionSystematicErrors(larCount, larBkg, larBkg_high, larBkg_low,
	                                 garCount, garBkg, garBkg_high, garBkg_low,
                                   larQbeam, garQbeam, 
                                   xsec, xsec_low, xsec_high, option);
  
  double sysError_minus = sysErrors.at(0);
  double sysError_plus = sysErrors.at(1);
  
  std::vector<double> totalErrors = {sqrt(TMath::Power(statError, 2) + TMath::Power(sysError_minus, 2)), sqrt(TMath::Power(statError, 2) + TMath::Power(sysError_plus, 2))};
  return totalErrors;
}



std::vector<double> GetTransmissionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option) {
  option = "normal";
  double larQbeamError_rel = sqrt(larQbeam)/larQbeam;
  double garQbeamError_rel = sqrt(garQbeam)/garQbeam;
  double larError_rel = sqrt(larCount)/(larCount-larBkg);
  double garError_rel = sqrt(garCount)/(garCount-garBkg);
  double larbkgError_rel = sqrt(larBkg)/(larCount-larBkg);
  double garbkgError_rel = sqrt(garBkg)/(garCount-garBkg);
  double larbkgError_minus_rel, larbkgError_plus_rel, garbkgError_minus_rel, garbkgError_plus_rel;
  double statError_transmission_minus_rel, statError_transmission_plus_rel;
  double statError_xsection_minus_abs, statError_xsection_plus_abs;
  double sysError_xsection_minus_abs, sysError_xsection_plus_abs; //separately calculated. 
  double totalError_xsection_minus_abs, totalError_xsection_plus_abs;
  if(option=="normal") {
    larbkgError_minus_rel = (larBkg-larBkg_low)/(larCount-larBkg);
    larbkgError_plus_rel = (larBkg_high-larBkg)/(larCount-larBkg); 
    garbkgError_minus_rel = (garBkg-garBkg_low)/(garCount-garBkg);
    garbkgError_plus_rel = (garBkg_high-garBkg)/(garCount-garBkg);	
    statError_transmission_minus_rel = sqrt(larError_rel*larError_rel + garError_rel*garError_rel + 
                                           larbkgError_minus_rel*larbkgError_minus_rel + garbkgError_minus_rel*garbkgError_minus_rel + 
                                           larQbeamError_rel*larQbeamError_rel + garQbeamError_rel*garQbeamError_rel);
    statError_transmission_plus_rel = sqrt(larError_rel*larError_rel + garError_rel*garError_rel + 
                                           larbkgError_plus_rel*larbkgError_plus_rel + garbkgError_plus_rel*garbkgError_plus_rel + 
                                           larQbeamError_rel*larQbeamError_rel + garQbeamError_rel*garQbeamError_rel);
  }
  else if(option=="conservative") {
    statError_transmission_minus_rel = sqrt(larError_rel*larError_rel + garError_rel*garError_rel + 
                                    larbkgError_rel*larbkgError_rel+ garbkgError_rel*garbkgError_rel + 
                                    larQbeamError_rel*larQbeamError_rel + garQbeamError_rel*garQbeamError_rel);
    statError_transmission_plus_rel = statError_transmission_minus_rel;
    
  }
  else cout<<"Error in GetXsectionTotalErrors(): Wrong option for error calculation!"<<endl;
  
  std::vector<double> totalErrors = {statError_transmission_minus_rel, statError_transmission_plus_rel};
  return totalErrors;
}
