/*************************************************************************
    > File Name: PMT2time.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Mon Dec 16 00:40:16 2019
 ************************************************************************/
#include "ArtieStyle.C"
void PMT2time() {
std::vector<int> fLArRunNos = {20831, 20832, 20833, 20834, 20835, 20836, 20837, 20838, 20839, 20840, // 10/11/2019
  	                             20841, 20842, 20843, 20844, 20845, 20846, 20847, 20848, 
  	                             20849, 20850, // 10/11/2019
  	                           20852, 20853, 20854,                                                // 10/11/2019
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
    //t->Draw("Qbeam>>hqbeam(1000, 0, 1e13)");
    
    // PMT time
    t->Draw("(timestamp2+timestamp3)/2>>h(1000, 0, 1e13)","det_flag==23");
    //t->Draw("timestamp2>>h(1000, 0, 1e13)");
    TH1I *h = (TH1I*)gDirectory->Get("h");
    h->SetName(Form("h_%d", runNo));
    for(int i=0;i<h->GetNbinsX(); i++) {
    	if(h->GetBinContent(i+1) == 0 || i==h->GetNbinsX()-1) {
        lasttime += i*10;
        endtime.push_back(lasttime);
        break;
      }
      time.push_back(i*10 + lasttime);
      count.push_back(h->GetBinContent(i+1));
    }
	  fileNo ++;
  }
  
  c1->cd();
  TGraph * gr = new TGraph();
  for(int i=0; i<time.size(); i++) {
    gr->SetPoint(i, time.at(i), count.at(i));	
  }
  gr->GetXaxis()->SetTitle("time [s]");
  gr->GetYaxis()->SetTitle("count [/10s]");
  gr->Draw("ap*");
  fileNo = 0;
  for(int i=0; i<endtime.size(); i++) {
    line[i] = new TLine();
	  line[i]->SetLineWidth(1);
	  line[i]->SetLineColor(kGray);
	  double xValue = endtime.at(i);
	  double yValue = gr->GetYaxis()->GetXmax();
	  line[i]->DrawLine(xValue, 0, xValue, yValue);
  }
  
}
