/*************************************************************************
    > File Name: AnalyzeHisto.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#include "ArtieStyle.C"
#include "Parameters.C"

#include <iostream>
#include <vector>


int qbeamtot_lar = 0;
int qbeamtot_gar = 0;
bool CorrectAir = true; // "true" if use air data

void MergeFiles();
void PlotArgon();
void XsecArgon();

//------------------------------------------------------------------------------
// Main function
void ArgonXsec() {
	// set styles
	SetArtieStyle();
	
	// Merge files
	MergeFiles();

	// Calculate argon cross-section
	XsecArgon();
	
	// Make argon plots
	PlotArgon();
	
	// Close file
	//f1->Close();
}

void MergeFiles() {
	
	// Merge target sample files
	gSystem->Exec("rm output/sample/*.root");
	
	// Liquid argon data set#1
	for(int runNo=20831; runNo<20855; runNo++) {
	  TString filename = Form("output/Run_%d_output_L1.root", runNo);	
	  gSystem->Exec(Form("cp %s output/sample/.", filename.Data()));
	  TFile f(filename);
	  if(f.IsZombie()) {
	  	cout<<"Error: File "<<filename<<" not found!"<<endl;
      continue;
    }
	  qbeamtot_lar += ((TH1I*)f.Get("data_hQbeamTot"))->GetBinContent(1)*1.0/1e3;
	  cout<<"Run "<<runNo<<", qbeamtot_lar = "<<qbeamtot_lar<<endl;
	}
//	// Liquid argon data set#2
//	for(int runNo=20993; runNo<20998; runNo++) {
//	  TString filename = Form("output/Run_%d_output_L1.root", runNo);	
//	  gSystem->Exec(Form("cp %s output/sample/.", filename.Data()));
//	  TFile f(filename);
//	  if(f.IsZombie()) {
//      continue;
//    }
//	  qbeamtot_lar += ((TH1I*)f.Get("data_hQbeamTot"))->GetBinContent(1)*1.0/1e3;
//	  cout<<"Run "<<runNo<<", qbeamtot_lar = "<<qbeamtot_lar<<endl;
//	}
	// Add sample files
	gSystem->Exec("hadd output/sample/sample.root output/sample/*.root");
	
	// Merge compensator files
  gSystem->Exec("rm output/compensator/*.root");
  // Air data set#1
	for(int runNo=20868; runNo<20881; runNo++) {
	  TString filename = Form("output/Run_%d_output_L1.root", runNo);	
	  gSystem->Exec(Form("cp %s output/compensator/.", filename.Data()));
	  TFile f(filename, "update");
	  if(f.IsZombie()) {
      continue;
    }
	  qbeamtot_gar += ((TH1I*)f.Get("data_hQbeamTot"))->GetBinContent(1)*1.0/1e3;
	  cout<<"Run "<<runNo<<", qbeamtot_gar = "<<qbeamtot_gar<<endl;
	} 
//	// Air data set#2
//	for(int runNo=21101; runNo<21116; runNo++) {
//	  TString filename = Form("output/Run_%d_output_L1.root", runNo);	
//	  gSystem->Exec(Form("cp %s output/gar/.", filename.Data()));
//	  TFile f(filename, "update");
//	  if(f.IsZombie()) {
//      continue;
//    }
//	  qbeamtot_gar += ((TH1I*)f.Get("data_hQbeamTot"))->GetBinContent(1)*1.0/1e3;
//	  cout<<"Run "<<runNo<<", qbeamtot_gar = "<<qbeamtot_gar<<endl;
//	}

//  //Gas argon data set 
//	gSystem->Exec("rm output/compensator/*.root");
//	for(int runNo=21081; runNo<21089; runNo++) {
//	  TString filename = Form("output/Run_%d_output_L1.root", runNo);	
//	  gSystem->Exec(Form("cp %s output/gar/.", filename.Data()));
//	  TFile f(filename, "update");
//	  if(f.IsZombie()) {
//      continue;
//    }
//	  qbeamtot_gar += ((TH1I*)f.Get("data_hQbeamTot"))->GetBinContent(1)*1.0/1e3;
//	  cout<<"Run "<<runNo<<", qbeamtot_gar = "<<qbeamtot_gar<<endl;
//	}

	// Add compensator files
	gSystem->Exec("hadd output/compensator/compensator.root output/compensator/*.root");
}

void XsecArgon() {

  // get effective density of argon
  double n_LAr = Parameters::GetColumnDensity("Argon");
  double n_AirNitrogen = Parameters::GetColumnDensity("AirNitrogen");
  double n_AirOxygen = Parameters::GetColumnDensity("AirOxygen");
  	
  // get Nitrogen cross-section
  double x = 0, y = 0;
	int counter = 0;
  TGraph *grNitrogen = new TGraph();
  std::ifstream fNitrogen("xsec/xsec_tot_N.dat", ios::in);
  while(!fNitrogen.eof() ) {
    fNitrogen>>x>>y;
    grNitrogen->SetPoint(counter, x*1e6, y);
    counter++;   
  } 
  // get Oxygen cross-section
  counter = 0;
  TGraph *grOxygen = new TGraph();
  std::ifstream fOxygen("xsec/xsec_tot_O.dat", ios::in);
  while(!fOxygen.eof() ) {
    fOxygen>>x>>y;
    grOxygen->SetPoint(counter, x*1e6, y);
    counter++;
  }
  
  // open root files
	TFile* f1 = new TFile("output/sample/sample.root", "read");
	TFile* f2 = new TFile("output/compensator/compensator.root", "read");
	TFile* f3 = new TFile("output/xsection/ArgonXsec.root", "recreate");
  
  // find TOF histograms from root file
  TH1D *tof_lar = (TH1D*)f1->Get("data_tof_linearbin");
  TH1D *tof_gar = (TH1D*)f2->Get("data_tof_linearbin");
  
  // tranmission vs tof (lAr vs gAr, tof linear bin)
	TH1D* hTrans_vs_tof = (TH1D*)tof_lar->Clone();
	hTrans_vs_tof->Reset();
	hTrans_vs_tof->SetNameTitle("Trans_vs_tof","Transmission");
	hTrans_vs_tof->SetXTitle("TOF [ns]");
	hTrans_vs_tof->SetYTitle("Transmission Coefficient");
	
	// argon cross-section vs tof (lAr vs gAr, energy log bin)
	TH1D* hXsec_vs_tof= (TH1D*)tof_lar->Clone();
	hXsec_vs_tof->Reset();
	hXsec_vs_tof->SetNameTitle("xsec_vs_tof","Cross-section");
	hXsec_vs_tof->SetXTitle("TOF [ns]");
	hXsec_vs_tof->SetYTitle("Cross-section [barn]");
	
	double Air_cor = 0;
  
  // loop over TOF bins
  for(int i=0; i<=hXsec_vs_tof->GetNbinsX(); i++) {
    double transCoeff = 1.;
    double xsec = 999.;
    int larCount = tof_lar->GetBinContent(i+1);
    int garCount = tof_gar->GetBinContent(i+1);   
    double larError = TMath::Sqrt(larCount)/larCount;
    double garError = TMath::Sqrt(garCount)/garCount;
    double transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    double xsecError = (1./n_LAr)*transCoeffError;       
    if(garCount>0.) {
    	transCoeff = larCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_tof->SetBinContent(i+1, transCoeff);
      hTrans_vs_tof->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.) xsec = -1.0*log(transCoeff)/n_LAr; 
    if(xsec>999) xsec = 999;
    hXsec_vs_tof->SetBinContent(i+1,xsec);
    hXsec_vs_tof->SetBinError(i+1, xsecError);
    cout<<hXsec_vs_tof->GetBinCenter(i+1)/1000<<", "<<larCount<<", "<<garCount<<", "<<transCoeff<<", "<<xsec<<endl;
  }
  f3->cd(); hTrans_vs_tof->Write(); hXsec_vs_tof->Write();
  
  // find energy histograms from file
  TH1D *eneLinearBin_lar = (TH1D*)f1->Get("data_energy_linearbin");
  TH1D *eneLinearBin_gar = (TH1D*)f2->Get("data_energy_linearbin");
  
  // tranmission vs energy (lAr vs gAr, energy linear bin)
	TH1D* hTrans_vs_e_linearbin = (TH1D*)eneLinearBin_lar->Clone();
	hTrans_vs_e_linearbin->Reset();
	hTrans_vs_e_linearbin->SetNameTitle("Trans_vs_e_linearbin","Transmission(linear bin)");
	hTrans_vs_e_linearbin->SetXTitle("Energy [eV]");
	hTrans_vs_e_linearbin->SetYTitle("Transmission");
	f3->cd(); hTrans_vs_e_linearbin->Write();
	
	// argon cross-section vs energy lAr vs gAr, energy linear bin		
	TH1D* hXsec_vs_e_linearbin = (TH1D*)eneLinearBin_lar->Clone();
	hXsec_vs_e_linearbin->Reset();
	hXsec_vs_e_linearbin->SetNameTitle("xsec_vs_e_linearbin","Cross-section (linear bin)");
	hXsec_vs_e_linearbin->SetXTitle("Energy [eV]");
	hXsec_vs_e_linearbin->SetYTitle("Cross-section [barn]");
  
  // loop over energy bins
  for(int i=0; i<hXsec_vs_e_linearbin->GetNbinsX(); i++) {
  	// get correction factor
  	double energy = hXsec_vs_e_linearbin->GetBinCenter(i+1);
  	double xsecN = grNitrogen->Eval(energy);
  	double xsecO = grOxygen->Eval(energy);
  	if(CorrectAir) Air_cor = (n_AirNitrogen*xsecN) + (n_AirOxygen*xsecO);
  	// calculate cross-section
  	double transCoeff = 1.;
  	double xsec = 999.;
  	int larCount = eneLinearBin_lar->GetBinContent(i+1);
    int garCount = eneLinearBin_gar->GetBinContent(i+1);   
    double larError = TMath::Sqrt(larCount)/larCount;
    double garError = TMath::Sqrt(garCount)/garCount;
    double transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    double xsecError = (1./n_LAr)*transCoeffError;       
    if(garCount>0.) {
    	transCoeff = larCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_e_linearbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_linearbin->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.) xsec=(Air_cor-log(transCoeff))/n_LAr; 
    hXsec_vs_e_linearbin->SetBinContent(i+1, xsec);
    hXsec_vs_e_linearbin->SetBinError(i+1, xsecError);
  }
  
  f3->cd(); 
  hTrans_vs_e_linearbin->Write();
  hXsec_vs_e_linearbin->Write();
  
  // find energy histograms from file
  TH1D *eneLogBin_lar = (TH1D*)f1->Get("data_energy_logbin");
  TH1D *eneLogBin_gar = (TH1D*)f2->Get("data_energy_logbin");
  
  // tranmission vs energy (lAr vs gAr, energy log bin)
	TH1D* hTrans_vs_e_logbin = (TH1D*)eneLogBin_lar->Clone();
	hTrans_vs_e_logbin->Reset();
	hTrans_vs_e_logbin->SetNameTitle("Trans_vs_e_logbin","Transmission(log bin)");
	hTrans_vs_e_logbin->SetXTitle("Energy [eV]");
	hTrans_vs_e_logbin->SetYTitle("Transmission");
	f3->cd(); hTrans_vs_e_logbin->Write();
	
	// argon cross-section vs energy lAr vs gAr, energy log bin	
	
	TH1D* hXsec_vs_e_logbin = (TH1D*)eneLogBin_lar->Clone();
	hXsec_vs_e_logbin->Reset();
	hXsec_vs_e_logbin->SetNameTitle("xsec_vs_e_logbin","Cross-section (log bin)");
	hXsec_vs_e_logbin->SetXTitle("Energy [eV]");
	hXsec_vs_e_logbin->SetYTitle("Cross-section [barn]");
  
  // loop over energy bins
  for(int i=0; i<hXsec_vs_e_logbin->GetNbinsX(); i++) {
  	// get correction factor
  	double energy = hXsec_vs_e_linearbin->GetBinCenter(i+1);
  	double xsecN = grNitrogen->Eval(energy);
  	double xsecO = grOxygen->Eval(energy);
  	if(CorrectAir) Air_cor = (n_AirNitrogen*xsecN) + (n_AirOxygen*xsecO);
  	// calculate cross-section
  	double transCoeff = 1.;
  	double xsec = 999.;
  	int larCount = eneLogBin_lar->GetBinContent(i+1);
    int garCount = eneLogBin_gar->GetBinContent(i+1); 
    double larError = TMath::Sqrt(larCount)/larCount;
    double garError = TMath::Sqrt(garCount)/garCount;
    double transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    double xsecError = (1./n_LAr)*transCoeffError;       
    if(garCount>0.) {
    	transCoeff = larCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_e_logbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_logbin->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.) xsec=(Air_cor-log(transCoeff))/n_LAr;
    hXsec_vs_e_logbin->SetBinContent(i+1, xsec);
    hXsec_vs_e_logbin->SetBinError(i+1, xsecError);
  }
  f3->cd(); 
  hTrans_vs_e_logbin->Write();
  hXsec_vs_e_logbin->Write();
  
  // close files
  f1->Close();
  f2->Close();
  f3->Close();
}

void PlotArgon() {
	
	// open root File
	TFile* f1 = new TFile("output/sample/sample.root", "update");
	TFile* f2 = new TFile("output/compensator/compensator.root", "update");
	TFile* f3 = new TFile("output/xsection/ArgonXsec.root", "update");
	
	TCanvas *c[20];
  TLegend *l[20];
  int ir= 0;
  
  // total beam charge
  int qbeamtot_lar = ((TH1I*)f1->Get("data_hQbeamTot"))->GetBinContent(1);
  int qbeamtot_gar = ((TH1I*)f2->Get("data_hQbeamTot"))->GetBinContent(1);
	
	// TOF
  TH1D* htof_lar = (TH1D*)f1->Get("data_tof_linearbin");
  TH1D* htof_gar = (TH1D*)f2->Get("data_tof_linearbin");
  
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();	   
  c[ir]->SetLogx();
	c[ir]->SetLogy();  
	htof_gar->SetTitle("Time-of-Flight");
	htof_gar->SetXTitle("Time-of-Flight [ns]");
  htof_gar->SetYTitle("Count [/10ns]");
  //htof_gar->GetYaxis()->SetRangeUser(0,henergy_gar->GetMaximum()*1.6);
  htof_gar->SetLineColor(4);
  htof_gar->SetMarkerStyle(20);
  htof_gar->SetMarkerColor(4);    
  //htof_gar->SetMinimum(0);
  htof_gar->Draw("PE");
  htof_lar->SetXTitle("Time-of-Flight [ns]");
  htof_lar->SetYTitle("Count [/10ns]");
  htof_lar->SetLineColor(2);
  htof_lar->SetMarkerStyle(20);
  htof_lar->SetMarkerColor(2);
  htof_lar->Draw("PEsame");
	l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(htof_gar,"GAr-fill","l");
  l[ir]->AddEntry(htof_lar,"LAr-fill","l");
  l[ir]->Draw("same");
  f3->cd(); c[ir]->Write();
  
  // argon Energy
  TH1D* henergy_lar = (TH1D*)f1->Get("data_energy_logbin");
  TH1D* henergy_gar = (TH1D*)f2->Get("data_energy_logbin");
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  //c[ir]->SetLogx();
	c[ir]->SetLogy();   
	henergy_gar->SetTitle("Energy from TOF (log bin)");      
  henergy_gar->SetXTitle("Energy [eV]");
  henergy_gar->SetYTitle("Count [/bin]");
  //henergy_gar->GetYaxis()->SetRangeUser(0,henergy_gar->GetMaximum()*1.6);
  henergy_gar->SetLineColor(4);
  henergy_gar->SetMarkerStyle(20);
  henergy_gar->SetMarkerColor(4);    
  //henergy_gar->SetMinimum(0);
  henergy_gar->Draw("PE");
  henergy_lar->Scale(1.0*qbeamtot_gar/qbeamtot_lar);
  henergy_lar->SetXTitle("Energy [eV]");
  henergy_lar->SetYTitle("Count [/bin]");
  henergy_lar->SetLineColor(2);
  henergy_lar->SetMarkerStyle(20);
  henergy_lar->SetMarkerColor(2);
  henergy_lar->Draw("PEsame"); 
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(henergy_gar,"GAr-fill","l");
  l[ir]->AddEntry(henergy_lar,"LAr-fill","l");
  l[ir]->Draw("same");
  f3->cd(); c[ir]->Write();
 
  // Transmission vs tof, linear bin
	TH1D* hTrans_vs_tof = (TH1D*)f3->Get("Trans_vs_tof");
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  hTrans_vs_tof->SetXTitle("Time-of-Flight (ns)");
  hTrans_vs_tof->SetYTitle("Transmission coefficient");
  hTrans_vs_tof->SetLineColor(4);
  hTrans_vs_tof->SetMarkerStyle(20);
  hTrans_vs_tof->SetMarkerColor(4);
  hTrans_vs_tof->Draw("hist");
  f3->cd(); c[ir]->Write();
  
  // Transmission vs energy, linearbin
	TH1D* hTrans_vs_e_linearbin = (TH1D*)f3->Get("Trans_vs_e_linearbin");
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  hTrans_vs_e_linearbin->SetXTitle("Kinetic Energy (eV)");
  hTrans_vs_e_linearbin->SetYTitle("Transmission coefficient");
  hTrans_vs_e_linearbin->SetLineColor(4);
  hTrans_vs_e_linearbin->SetMarkerStyle(20);
  hTrans_vs_e_linearbin->SetMarkerColor(4);
  hTrans_vs_e_linearbin->Draw("hist");
  f3->cd(); c[ir]->Write();
  
	// Transmission vs energy, logbin
	TH1D* hTrans_vs_e_logbin = (TH1D*)f3->Get("Trans_vs_e_logbin");
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  hTrans_vs_e_logbin->SetXTitle("Kinetic Energy (eV)");
  hTrans_vs_e_logbin->SetYTitle("Transmission coefficient");
  hTrans_vs_e_logbin->SetLineColor(4);
  hTrans_vs_e_logbin->SetMarkerStyle(20);
  hTrans_vs_e_logbin->SetMarkerColor(4);
  hTrans_vs_e_logbin->Draw("hist");
  f3->cd(); c[ir]->Write();
  
  // ENDF natural argon
  TFile *fENDF = new TFile("xsec/xsec_tot_argon_nat.root");	
	TGraph *grENDF = (TGraph*)fENDF->Get("Ar-nat");
	grENDF->SetNameTitle("ENDF Ar-nat", "ENDF Ar-nat");  
  grENDF->SetLineColor(1);
  grENDF->SetLineWidth(2);  
  TGraph *grENDF_rescale = new TGraph();  
  int nPoints = grENDF->GetN(); // number of points 
  for(int i=0; i < nPoints; ++i) {
     double x,y;
     grENDF->GetPoint(i, x, y); //eV
     grENDF_rescale->SetPoint(i, x*1000, y); 
  }                        
  grENDF_rescale->GetXaxis()->SetTitle("Energy [eV]");
  grENDF_rescale->GetYaxis()->SetTitle("Cross-section [barn]");
  fENDF->Close();
  delete fENDF; fENDF = 0;
  
  // Winters' natural Argon
  double x = 0, y = 0, dx = 0, dy=0;
	int counter = 0;
  TGraphErrors *grWinters = new TGraphErrors();
  std::ifstream fWinters("xsec/Winters.txt", ios::in);
  while(!fWinters.eof() ) {
    fWinters>>x>>y>>dy;
    grWinters->SetPoint(counter, x*1e6, y);
    grWinters->SetPointError(counter, dx, dy);
    counter++;   
  }
  grWinters->SetNameTitle("Winters' data", "Winters' data");  
  grWinters->SetLineColor(2);
  grWinters->SetMarkerColor(2);
  grWinters->SetLineWidth(2);
  
  
  // Cross-section vs TOF
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  c[ir]->SetLogy();  
  TH1D* hxsec_vs_tof = (TH1D*)f3->Get("xsec_vs_tof");	
  hxsec_vs_tof->SetXTitle("TOF (ns)");
  hxsec_vs_tof->SetYTitle("#sigma_{tot} (b)");
  hxsec_vs_tof->SetLineColor(4);
  hxsec_vs_tof->SetMarkerStyle(20);
  hxsec_vs_tof->SetMarkerColor(4);  
  hxsec_vs_tof->Draw("PE");
  f3->cd(); c[ir]->Write();  
  
  // Cross-section vs energy from TOF spectrum
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  c[ir]->SetLogy();  
  TGraphErrors *grxsec_vs_e = new TGraphErrors();
  double flightPath = Parameters::GetFlightPath();
	double tofoffset = Parameters::GetTofOffset();
  for(int i=0;i<hxsec_vs_tof->GetNbinsX();i++) {
  	double e = Parameters::GetEnergyFromTOF(flightPath, hxsec_vs_tof->GetBinCenter(i+1)*1e-3, tofoffset)*1000;
    grxsec_vs_e->SetPoint(i, e, hxsec_vs_tof->GetBinContent(i+1));	
    grxsec_vs_e->SetPointError(i, 0, hxsec_vs_tof->GetBinError(i+1));
  }
  grxsec_vs_e->GetXaxis()->SetTitle("Kinetic Energy (eV)");
  grxsec_vs_e->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  grxsec_vs_e->SetLineColor(4);
  grxsec_vs_e->SetMarkerColor(4);
  grENDF_rescale->SetTitle("Cross-section converted from <Xsection:TOF>");
  grENDF_rescale->DrawClone("al");
  grWinters->Draw("Psame");
  grxsec_vs_e->Draw("Psame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(grxsec_vs_e,"ARTIE","l");
  l[ir]->Draw("same");
  f3->cd(); c[ir]->Write();  
  
  
  // Cross-section vs energy, linearbin
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  c[ir]->SetLogy();  
  
	TH1D* hxsec_vs_e_linearbin = (TH1D*)f3->Get("xsec_vs_e_linearbin");	
  hxsec_vs_e_linearbin->SetXTitle("Kinetic Energy (eV)");
  hxsec_vs_e_linearbin->SetYTitle("#sigma_{tot} (b)");
  hxsec_vs_e_linearbin->SetLineColor(4);
  hxsec_vs_e_linearbin->SetMarkerStyle(20);
  hxsec_vs_e_linearbin->SetMarkerColor(4);
  grENDF_rescale->SetTitle("Cross-section (linearbin)");
  grENDF_rescale->DrawClone("al");
  grWinters->Draw("Psame");
  hxsec_vs_e_linearbin->Draw("PEsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(hxsec_vs_e_linearbin,"ARTIE (linear bin)","l");
  l[ir]->Draw("same");
  f3->cd(); c[ir]->Write();  
  
  
	// Cross-section vs energy, logbin
	ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  c[ir]->SetLogy();  
	TH1D* hxsec_vs_e_log = (TH1D*)f3->Get("xsec_vs_e_logbin");	
  hxsec_vs_e_log->SetXTitle("Kinetic Energy (eV)");
  hxsec_vs_e_log->SetYTitle("#sigma_{tot} (b)");
  hxsec_vs_e_log->SetLineColor(4);
  hxsec_vs_e_log->SetMarkerStyle(20);
  hxsec_vs_e_log->SetMarkerColor(4);
  grENDF_rescale->SetTitle("Total Cross-section (logbin)");
  grENDF_rescale->DrawClone("al");
  grWinters->Draw("Psame");
  hxsec_vs_e_log->Draw("PEsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(hxsec_vs_e_log,"ARTIE (log bin)","l");
  l[ir]->Draw("same");
  
  f3->cd(); c[ir]->Write();
  
}