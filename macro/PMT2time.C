/*************************************************************************
    > File Name: PMT2time.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Mon Dec 16 00:40:16 2019
 ************************************************************************/
#include "ArtieStyle.C"
#include "ArtieData.C"
#include "Parameters.C"
#include "ObjectManager.C"
#include "EventCuts.C"


// 02/23/2022 findings:
// Run21004: timestamp cut between 5700 and 6300 needs to be applied

void PMT2time() {
bool dotimecut = true;
EventCuts *cut = EventCuts::Instance();
if(cut->fRoimap.empty()) {
	  cout<<"Scaler time stamp cut not loaded"<<endl;
	  return;
	}
	
	
std::vector<int> fLArRunNos = {20833, 20836, 20838, // 10/11/2019
  	                             20841, 20842, 20845, 20846, 
  	                             20849,  	                            
  	                             20993, 20994, 20995, 20996, 20997,                                   // 10/14/2019
  	                             21004, 21005, 21006};                                                // 10/15/2019
  std::vector<int> fGArRunNos = {21014, 21015, 21016, 21017, 21018, 21019, 21020, 21021, 21022,        // 10/17/2019
  	                             21081, 21082, 21083, 21084, 21085, 21086, 21087, 21088, 21089};       // 10/19/2019	
	SetArtieStyle();
	TGaxis::SetMaxDigits(4);
  vector<double> time;
  vector<int> count;
  vector<double> endtime;
  TLine *line[100];
  int fileNo = 0;
  double lasttime = 0;
  TH1D *hPMTrate = new TH1D("hPMTrate","hPMTrate", 1000, 0, 6000);
  //TH1D *hPMTrate = new TH1D("hPMTrate","hPMTrate", 1000, 0, 100);
  
  TCanvas *c0 = new TCanvas("c0", "c0", 0, 0, 800, 600);
  TCanvas *c1 = new TCanvas("c1", "c1", 0, 0, 800, 600);
  
  TGraph* Count_qbeam = new TGraph();
  TGraph* Count_t0 = new TGraph();
  for(int i=0; i<fLArRunNos.size(); i++) {
  	int runNo = fLArRunNos.at(i);
    TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
    cout<<filename<<endl;
    TFile *f = new TFile(filename);
    if(f->IsZombie()) continue;
    TTree *t = (TTree*)f->Get("artie");
    
    // Qbeam
    c0->cd();
    t->Draw("Qbeam:timestamp2/1e9>>hqbeam(1000, 0, 6e4, 3000, 0, 3000e3)", "det_flag==23 && Qbeam>2.6e6" );
    TH2D* hqbeam = (TH2D*)gDirectory->Get("hqbeam");
    hqbeam->ProfileX();
    TH1D* hqbeam_pfx = (TH1D*)gDirectory->Get("hqbeam_pfx");
    hqbeam_pfx->SetName(Form("hqbeam_pfx_%d", runNo));
    hqbeam_pfx->Draw();

    
    // PMT time
    c1->cd();
    t->Draw("timestamp2/1e9>>hrate(1000, 0, 6e4)","det_flag==23");
    TH1I *hrate = (TH1I*)gDirectory->Get("hrate");
    hrate->SetName(Form("hrate_%d", runNo));
    
    // Load time cuts
    std::map<int, std::vector<Regionofinterest>>::iterator iter;
	  iter = cut->fRoimap.find(runNo);
	  if (iter == cut->fRoimap.end()) {
      cout << "not find the cut for Run "<< runNo << endl;
      return;	
    }
    
	  int nCuts = cut->fRoimap[runNo].size();
	  for(int i=0;i<nCuts;i++) {
      cout<<"roi = "<<cut->fRoimap[runNo].at(i).low<<"\t"<<cut->fRoimap[runNo].at(i).high<<endl;
	  }
    
    // shift timestamps by file
    for(int i=0;i<hrate->GetNbinsX(); i++) {
    	double thistime = hrate->GetBinCenter(i+1);
    	double thisrate = hrate->GetBinContent(i+1);
    	double thisqbeam = hqbeam_pfx->GetBinContent(i+1);
    	bool okay = 0;
    	if(dotimecut) {    		
    		for(int i=0;i<nCuts;i++) {    			
	        bool thisroi = (thistime>cut->fRoimap[runNo].at(i).low && thistime<cut->fRoimap[runNo].at(i).high);
	        okay = okay || thisroi;
	      }
	      //cout<<i<<"\t"<<thistime<<"\t"<<okay<<endl;
	      
	      if(!okay) thisrate = 0;
    	}
    	else thisrate = hrate->GetBinContent(i+1);

    	// find the last bin with rate greater than zero
    	if(hrate->GetBinContent(i+1) == 0 || i==hrate->GetNbinsX()-1) {
        lasttime += i*60;
        endtime.push_back(lasttime);
        break; // move to the next data file
      }
      
      time.push_back(i*60 + lasttime); // shift the time stamps
      if(thisqbeam!=0) {
      	count.push_back(thisrate/thisqbeam*1e6);
      	hPMTrate->Fill(thisrate/thisqbeam*1e6);
      }
      else count.push_back(0);
      

    }
	  fileNo ++;
  }
  
  
  TCanvas *c2 = new TCanvas("c2", "c2", 0, 0, 800, 600);
  
  TGraph * gr = new TGraph();
  for(int i=0; i<time.size(); i++) {
    gr->SetPoint(i, time.at(i), count.at(i));	
  }
  gr->GetXaxis()->SetTitle("time [s]");
  gr->GetYaxis()->SetTitle("Rate [/60s/(qbeam*1e6)]");
  //gr->SetLineColor(4);
  gr->SetLineWidth(2);
  gr->Draw("al");
  fileNo = 0;
  for(int i=0; i<endtime.size(); i++) {
    line[i] = new TLine();
	  line[i]->SetLineWidth(1);
	  line[i]->SetLineColor(kGray);
	  double xValue = endtime.at(i);
	  double yValue = gr->GetYaxis()->GetXmax();
	  line[i]->DrawLine(xValue, 0, xValue, yValue);
  }
  
  TCanvas *c3 = new TCanvas("c3", "c3", 0, 0, 800, 600);
  hPMTrate->GetXaxis()->SetTitle("Rate [/60s/(qbeam*1e6)");
  hPMTrate->GetYaxis()->SetTitle("Count (/bin)");
  hPMTrate->Draw();
}
