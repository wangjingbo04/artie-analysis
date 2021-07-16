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

double GetTimeSmear(double e, TH2D *hist2d);

//------------------------------------------------------------------------------
// Main function
void AlumBackground() {
	
	// set styles
	SetArtieStyle();
	
	TCanvas *c[20];
  TLegend *l[20];
  int ir= 0;
	
	// Get parameters
  double L = Parameters::GetFlightPath(); // m
  double dt = Parameters::GetTofOffset(); // us
  double t0Res = Parameters::GetT0Resolution(); // ns
  double detRes = Parameters::GetDetectorResolution(); // ns
  double n_Alum = Parameters::GetColumnDensity("Aluminium");
	
	// ENDF Aluminum cross-section
  TFile *fAlum = new TFile("xsec/sim_al6061.root");	
	TH1D *grENDF_al6061 = (TH1D*)fAlum->Get("hAl6061_ENDF");
	int npoint = 0;
	TGraph *grENDF_alum_alloy = new TGraph();
	grENDF_alum_alloy->SetNameTitle("Xsec_ENDF_Al6106", "Xsec_ENDF_Al6106");
	for(int i=0; i<grENDF_al6061->GetNbinsX(); i++) {
	  double e = grENDF_al6061->GetBinCenter(i+1);
	  double xsec = grENDF_al6061->GetBinContent(i+1);
	  if(e*1e6>0.1) {
	    grENDF_alum_alloy->SetPoint(i, e*1e6, xsec);
	    npoint++;
	  }
	}
	
	// open data file
	//TFile* f1 = new TFile("output/sample/sample.root", "update");
	//TH1D* hEnergy_gen = (TH1D*)f1->Get("data_energy_logbin");
	
	// Get 2D moderator function
  TFile *fModerator = new TFile("../TOF_Corrections/resolution13a.root");
  TH2D* histModerator2D = (TH2D*)fModerator->Get("tally15");
  
  // histograms
  // make variable log bins for energy
  const int nbins=1000;        
  double emin = 1.;
  double emax = 1.e7;
  double *ebins    = new double[nbins+1];
  double elogmin = TMath::Log10(emin);
  double elogmax = TMath::Log10(emax);
  double dloge   = (elogmax-elogmin)/((Double_t)nbins);
  for (int i=0;i<=nbins;i++) {
     double elog = elogmin+ i*dloge;
     ebins[i] = TMath::Exp( TMath::Log(10) * elog );
  }
  // generator energy
  TH1D* hEnergy_gen = new TH1D("","", nbins, ebins);
  hEnergy_gen->Reset();
  hEnergy_gen->SetNameTitle("Gen_Energy", "Gen_Energy");
  
  // true energy
  TH1D* hEnergy_true = (TH1D*)hEnergy_gen->Clone();
  hEnergy_true->Reset();
  hEnergy_true->SetNameTitle("True_Energy", "True_Energy");
  // true transmission
  TH1D* hTrans_true = (TH1D*)hEnergy_gen->Clone();
  hTrans_true->Reset();
  hTrans_true->SetNameTitle("True_Transmission", "True_Transmission");
  // true cross-section
  TH1D* hXsec_true = (TH1D*)hEnergy_gen->Clone();
  hXsec_true->Reset();
  hXsec_true->SetNameTitle("ENDF_Xsection", "ENDF cross-section");
  // model energy
  TH1D* hEnergy_model = (TH1D*)hEnergy_gen->Clone();
  hEnergy_model->Reset();
  hEnergy_model->SetNameTitle("Reco_Energy", "Reco_Energy");
  // model transmission
  TH1D* hTrans_model = (TH1D*)hEnergy_gen->Clone();
  hTrans_model->Reset();
  hTrans_model->SetNameTitle("Reco_Transmission", "Reco_Transmission");
  // model cross-section
  TH1D* hXsec_model = (TH1D*)hEnergy_gen->Clone();
  hXsec_model->Reset();
  hXsec_model->SetNameTitle("Model_Xsection", "Model cross-section");
  
  
  // fill true energy spectrum
  for(int i=0; i<hEnergy_gen->GetNbinsX(); i++) {
    hEnergy_gen->SetBinContent(i+1, 1000);
  }
  
  // set parameters
  TRandom3 randgen;
  double tof_true = 0., tof_model = 0., tof_model_corr = 0., tof_smear = 0.;
  double e_true = 0., e_model = 0.;
  double trans_true = 0., trans_model = 0.;
  double xsec = 0.;
  int count = 0;
  
  // Loop
  for(int i=0; i<hEnergy_gen->GetNbinsX(); i++) {	
    e_true = hEnergy_true->GetBinCenter(i+1);	
    if(e_true>5e6) continue;
    trans_true = exp(-1*grENDF_alum_alloy->Eval(e_true)*n_Alum); // ENDF transmission
    hTrans_true->SetBinContent(i+1, trans_true);
    count = hEnergy_gen->GetBinContent(i+1)*trans_true;
    hEnergy_true->SetBinContent(i+1, count);
    for(int j=0; j<count; j++) {
      tof_true = Parameters::GetTOFFromEnergy(L, e_true/1000, dt)*1000; // (m, keV, us) -> ns
      tof_smear = GetTimeSmear(e_true/1e6, histModerator2D)/(L/10); // relative delay in %    
     	tof_model = tof_true*(1. + tof_smear);
     	tof_model += randgen.Gaus(0, detRes);
     	tof_model += randgen.Uniform(-0.5*t0Res, 0.5*t0Res); // FWHM
     	tof_model_corr = Parameters::CalibrateTOF(tof_model);
     	e_model = Parameters::GetEnergyFromTOF(L, tof_model_corr*1.e-3, dt)*1.e3;     		
     	hEnergy_model->Fill(e_model);
    }
    for(int i=0; i<hEnergy_model->GetNbinsX(); i++) {
      trans_model = 1.0*hEnergy_model->GetBinContent(i+1)/hEnergy_gen->GetBinContent(i+1);
      hTrans_model->SetBinContent(i+1, trans_model);
    }
  }
  
  
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();	   
  //c[ir]->SetLogx();
	//c[ir]->SetLogy();  
	
  hEnergy_gen->SetLineColor(3);
  hEnergy_gen->Draw();
  hEnergy_true->SetLineColor(1);
  hEnergy_true->Draw("lsame");
  hEnergy_model->SetLineColor(2);
  hEnergy_model->Draw("same");
  
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();	
  hTrans_true->SetLineColor(1);
  hTrans_true->Draw();
  hTrans_model->SetLineColor(2);   
  hTrans_model->Draw("same");
  
  // Read data
  // open root File
	TFile* f1 = new TFile("output_dune/sample/sample.root", "update");
	TFile* f2 = new TFile("output_dune/compensator/compensator.root", "update");
	TFile* f3 = new TFile("output_dune/xsection/background.root", "update");
  int qbeamtot_alum = ((TH1I*)f1->Get("data_hQbeamTot"))->GetBinContent(1); //q_s
  int qbeamtot_air = ((TH1I*)f2->Get("data_hQbeamTot"))->GetBinContent(1); // q_o
  cout<<"qbeamtot_alum = "<<qbeamtot_alum<<endl;
  cout<<"qbeamtot_air = "<<qbeamtot_air<<endl;
  
  //energy
  TH1D *eneLogBin_alum = (TH1D*)f1->Get("data_energy_logbin");
  TH1D *eneLogBin_air = (TH1D*)f2->Get("data_energy_logbin");
  TH1D* hXsec_vs_e_logbin = (TH1D*)eneLogBin_alum->Clone();
  
  
  TH1D* hBkgLogBin_air = (TH1D*)eneLogBin_alum->Clone();
  hBkgLogBin_air->Reset();
  hBkgLogBin_air->SetNameTitle("hBkgLogBin_air", "hBkgLogBin_air");
  hBkgLogBin_air->SetXTitle("Energy [eV]");
	hBkgLogBin_air->SetYTitle("Count");
  TH1D* hBkgLogBin_alum = (TH1D*)eneLogBin_alum->Clone();
  hBkgLogBin_alum->Reset();
  hBkgLogBin_alum->SetNameTitle("hBkgLogBin_alum", "hBkgLogBin_alum");
  hBkgLogBin_alum->SetXTitle("Energy [eV]");
	hBkgLogBin_alum->SetYTitle("Count");
	int alumCount=0, airCount=0;
	double T=0, Tprim=0, bkg=0;
  for(int i=0; i<hXsec_vs_e_logbin->GetNbinsX(); i++) {
    alumCount = eneLogBin_alum->GetBinContent(i+1); // C_s
    airCount = eneLogBin_air->GetBinContent(i+1); // C_o
    T = hTrans_model->GetBinContent(i+1); //expected transmission 
    Tprim = qbeamtot_alum*1.0/qbeamtot_air*T;
    if((T-Tprim) != 0) bkg = (alumCount-(airCount*Tprim))*1.0/(T-Tprim); //background estimate
    else bkg = 0;
    cout<<hXsec_vs_e_logbin->GetBinCenter(i+1)<<", "<<T<<", "<<Tprim<<", "<<bkg<<endl;
    hBkgLogBin_air->SetBinContent(i+1, bkg);
    hBkgLogBin_alum->SetBinContent(i+1, bkg*T);
  }
  
  ir++;
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 800, 600);
  c[ir]->cd();
  hBkgLogBin_air->Draw();
  hBkgLogBin_alum->Draw("same"); 
    
  //c[ir]->SetLogx();
	//c[ir]->SetLogy(); 
	
}

//////////////////////////////////// Energy smearing ////////////////////////////////////
double GetTimeSmear(double e, TH2D *hist2d) { // (MeV, TH2D) -> %
  TAxis *xaxis = hist2d->GetXaxis();
  int binx = xaxis->FindBin(e);
  TH1D* hist_py = hist2d->ProjectionY("", binx, binx+1);
  return hist_py->GetRandom();
}