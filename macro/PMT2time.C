/*************************************************************************
    > File Name: PMT2time.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Mon Dec 16 00:40:16 2019
 ************************************************************************/
#include "ArtieStyle.C"
void PMT2time() {
	SetArtieStyle();
	TGaxis::SetMaxDigits(4);
  vector<double> time;
  vector<int> count;
  vector<double> endtime;
  TLine *line[100];
  int fileNo = 0;
  double lasttime = 0;
  TCanvas *c = new TCanvas("c", "c", 0, 0, 800, 600);
  for(int runNo=20852; runNo<20865; runNo++) {
    TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
    cout<<filename<<endl;
    TFile *f = new TFile(filename);
    if(f->IsZombie()) continue;  
    TTree *t = (TTree*)f->Get("artie");
    t->Draw("timestamp2>>h(1000, 0, 1e13)");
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
