/*************************************************************************
    > File Name: qbeamstability.C
    > Author: Jingbo Wang
    > Mail: jingbo.wang@sdsmt.edu
    > Created Time: Tue July 14 16:37:16 2021
 ************************************************************************/
#include "AtlasStyle.C"
#include "Parameters.C"


void qbeamstability() {
	SetAtlasStyle();
	TGaxis::SetMaxDigits(4);
	gStyle->SetOptStat(1);
	vector<double> time;
  vector<int> count;
  vector<double> endtime;
  double lasttime = 0;
  TLine *line_lar[100];
  TLine *line_gar[100];
  int fileNo = 0;
  int npoint = 0;
  double meanqbeam = 0;
  int nbins = 0;
  
  
  //liquid argon
	
	TH1D *hQbeam_LAr = new TH1D("hQbeam_LAr","hQbeam_LAr",200,2600e3, 3000e3);
	TH1D *hQbeam_LAr_mean = new TH1D("hQbeam_LAr_mean","hQbeam_LAr_mean",200,2600e3, 3000e3);


	std::vector<int> LArRunNos = Parameters::Instance()->GetLArRuns();
	
		
	TString s = "";
	for(int i=0; i<LArRunNos.size(); i++) {
		TString thisfile = Form("../stage1_processed/Run_%d_output_L1.root", LArRunNos.at(i));
		TFile flar(thisfile);
	  if(flar.IsZombie()) {
	  	cout<<"Error: File "<<thisfile<<" not found!"<<endl;
      continue;
    }
    double qbeam_lar = ((TH1I*)flar.Get("LAr_hQbeamTot"))->GetBinContent(1)*1.0;
    cout<<"Run "<<LArRunNos.at(i)<<", qbeam_lar = "<<qbeam_lar<<endl;
	  
	  // get qbeam histogram
	  TH1D *htemp = (TH1D*)flar.Get("LAr_qbeam");
	  for(int j=0;j<htemp->GetNbinsX();j++){
	  	double qbeam = htemp->GetBinContent(j+1);
	    if(qbeam>2600e3) {
	    	hQbeam_LAr->Fill(qbeam);
	    	meanqbeam += qbeam;
        time.push_back(npoint*60);
        count.push_back(qbeam);
        npoint++;
        nbins++;
      }
      if(j==htemp->GetNbinsX()-1) {   
      	endtime.push_back(time.back());
      }
	  }
	  meanqbeam = meanqbeam*1.0/nbins;
	  hQbeam_LAr_mean->Fill(meanqbeam);
	  meanqbeam = 0;
	  nbins = 0;
	}
	
	TCanvas *c1 = new TCanvas();
  hQbeam_LAr->GetXaxis()->SetTitle("Qbeam");
  hQbeam_LAr->Draw();
  TLegend *l1 = new TLegend(0.55,0.7,0.85,0.85);
  l1->AddEntry(hQbeam_LAr,"LAr-fill runs","l");
  l1->Draw("same");
	
	
	TCanvas *c2 = new TCanvas();
	TGraph * gr_lar = new TGraph();
  for(int i=0; i<time.size(); i++) {
    gr_lar->SetPoint(i, time.at(i), count.at(i));	
  }
  gr_lar->GetXaxis()->SetTitle("time [s]");
  gr_lar->GetYaxis()->SetTitle("count [/60s]");
  gr_lar->GetHistogram()->SetMaximum(3.e6);
  gr_lar->GetHistogram()->SetMinimum(2.e6);
  gr_lar->SetLineWidth(2);
  gr_lar->Draw("al");
  for(int i=0; i<endtime.size(); i++) {
    line_lar[i] = new TLine();
	  line_lar[i]->SetLineWidth(1);
	  line_lar[i]->SetLineColor(kGray);
	  double xValue = endtime.at(i);
	  line_lar[i]->DrawLine(xValue, 2e6, xValue, 3e6);
  }
  TLegend *l2 = new TLegend(0.55,0.7,0.85,0.85);
  l2->AddEntry(gr_lar,"LAr-fill runs","l");
  l2->Draw("same");
  
  
	cout<<s.Data()<<endl;
	
  
  
  // garseous argon

  npoint = 0;
  lasttime = 0;
  time.clear();
  count.clear();
  endtime.clear();
  
  TH1D *hQbeam_GAr = new TH1D("hQbeam_GAr","hQbeam_GAr",200,2600e3, 3000e3);
  TH1D *hQbeam_GAr_mean = new TH1D("hQbeam_GAr_mean","hQbeam_GAr_mean",200,2600e3, 3000e3);
  
  std::vector<int> GArRunNos = Parameters::Instance()->GetGArRuns();
  
  for(int i=0; i<GArRunNos.size(); i++) {
		TString thisfile = Form("../stage1_processed/Run_%d_output_L1.root", GArRunNos.at(i));
		TFile fgar(thisfile);
	  if(fgar.IsZombie()) {
	  	cout<<"Error: File "<<thisfile<<" not found!"<<endl;
      continue;
    }
    double qbeam_gar = ((TH1I*)fgar.Get("GAr_hQbeamTot"))->GetBinContent(1)*1.0;
    cout<<"Run "<<GArRunNos.at(i)<<", qbeam_gar = "<<qbeam_gar<<endl;
	  
	  // get qbeam histogram
	  TH1D *htemp_gar = (TH1D*)fgar.Get("GAr_qbeam");
	  for(int j=0;j<htemp_gar->GetNbinsX();j++){
	  	double qbeam = htemp_gar->GetBinContent(j+1);
	    if(qbeam>2600e3) {
	    	hQbeam_GAr->Fill(qbeam);
	    	meanqbeam += qbeam;
	    	time.push_back(npoint*60);
        count.push_back(qbeam);
        npoint++;  
        nbins++;  
      }
      if(j==htemp_gar->GetNbinsX()-1) {   
      	endtime.push_back(time.back());
      }
	  }
	  meanqbeam = meanqbeam*1.0/nbins;
	  hQbeam_GAr_mean->Fill(meanqbeam);
	  meanqbeam = 0;
	  nbins = 0;
	  
	}
	
	cout<<s.Data()<<endl;
	TCanvas *c3 = new TCanvas();
	hQbeam_GAr->GetXaxis()->SetTitle("Qbeam");
	hQbeam_GAr->Draw();
	TLegend *l3 = new TLegend(0.55,0.7,0.85,0.85);
  l3->AddEntry(hQbeam_GAr,"GAr-fill runs","l");
  l3->Draw("same");
	
	TCanvas *c4 = new TCanvas();
	TGraph * gr_gar = new TGraph();
  for(int i=0; i<time.size(); i++) {
    gr_gar->SetPoint(i, time.at(i), count.at(i));	
    cout<<i<<", "<<time.at(i)<<", "<<count.at(i)<<endl;;
  }
  gr_gar->GetXaxis()->SetTitle("time [s]");
  gr_gar->GetYaxis()->SetTitle("count [/60s]");
  gr_gar->GetHistogram()->SetMaximum(3.e6);
  gr_gar->GetHistogram()->SetMinimum(2.e6);
  gr_gar->SetLineWidth(2);
  gr_gar->Draw("al");

  for(int i=0; i<endtime.size(); i++) {
  	
    line_gar[i] = new TLine();
	  line_gar[i]->SetLineWidth(1);
	  line_gar[i]->SetLineColor(kGray);
	  double xValue = endtime.at(i);
	  line_gar[i]->DrawLine(xValue, 2e6, xValue, 3e6);
  }
  
  TLegend *l4 = new TLegend(0.55,0.7,0.85,0.85);
  l4->AddEntry(gr_gar,"GAr-fill runs","l");
  l4->Draw("same");
  
  
  new TCanvas();
  hQbeam_LAr_mean->GetXaxis()->SetTitle("Qbeam");
  hQbeam_LAr_mean->Draw();
  TLegend *l5 = new TLegend(0.55,0.7,0.85,0.85);
  l5->AddEntry(hQbeam_LAr_mean,"LAr-fill runs","l");
  l5->Draw("same");
  
  new TCanvas();
  hQbeam_GAr_mean->GetXaxis()->SetTitle("Qbeam");
  hQbeam_GAr_mean->Draw();
  TLegend *l6 = new TLegend(0.55,0.7,0.85,0.85);
  l6->AddEntry(hQbeam_GAr_mean,"GAr-fill runs","l");
  l6->Draw("same");
}