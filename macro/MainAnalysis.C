/*************************************************************************
    > File Name: MainAnalysis.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#include "ArtieStyle.C"
#include "ArtieData.C"
#include "ObjectManager.C"
#include "ArgonAnalyzer.C"

double n_LAr = 3.4955;

void MainAnalysis() {
	
	// Set style
	SetArtieStyle();
	
	// Object manager
	ObjectManager* objmanager = new ObjectManager();
	
	// Load liquid argon data
	ArtieData* lardata = new ArtieData(); // liquid argon data
	for(int i=20830; i<20861; i++) {
	  TString filename = Form("../stage0_root/S0Run_%d_500ns_CW_0ns_CBT_0ns_DEBT.root", i);	
	  lardata->AddFile(filename);
	}
	//lardata->AddFile("../stage0_root/S0Run_20852_500ns_CW_0ns_CBT_0ns_DEBT.root"); // Add files to Data objects
	//lardata->AddFile("../stage0_root/S0Run_20853_500ns_CW_0ns_CBT_0ns_DEBT.root"); //can add more files in this way
	
	// Load gaseous argon data
	ArtieData* gardata = new ArtieData(); // gaseous argon data
	for(int i=21014; i<21023; i++) {
	  TString filename = Form("../stage0_root/S0Run_%d_500ns_CW_0ns_CBT_0ns_DEBT.root", i);	
	  gardata->AddFile(filename);
	}
	//gardata->AddFile("../stage0_root/S0Run_20855_500ns_CW_0ns_CBT_0ns_DEBT.root");
	
	
	// Load data to ArgonAnalyzer class.
	ArgonAnalyzer *ArgonAna = new ArgonAnalyzer(objmanager); // launch ArgonAna
	ArgonAna->LoadData("LAr", lardata);
	ArgonAna->LoadData("GAr", gardata);

	// Do analysis in a ROOT tree loop, and write the output objects into a ROOT file managed by ObjectManager 
	ArgonAna->Execute(); // main analysis code
	// one can create a new class as ArgonAnalyzer.h, and do independent 
	// analysis in the new class. All the output root-type histograms 
	// and graphs should be pushed to ObjectManager. 
	  
  // Cross-section analysis

  // Put this chunk of code here for now, but it's better to move it to a seperate class
  TH1D *eneLogBin_Lar = (TH1D*)objmanager->FindObject("EneLogBin_Lar");
  TH1D *eneLogBin_Gar = (TH1D*)objmanager->FindObject("EneLogBin_Gar");
  TH1D *transmission_vs_e_logbin = (TH1D*)objmanager->FindObject("transmission_vs_e_logbin");
  TH1D *xsec_vs_e_logbin =(TH1D*)objmanager->FindObject("xsec_vs_e_logbin");
  for(int i=1; i<=xsec_vs_e_logbin->GetNbinsX(); i++) {
    double ratio = 1.;
    if(eneLogBin_Gar->GetBinContent(i)>0.) {
    	ratio = eneLogBin_Lar ->GetBinContent(i)/eneLogBin_Gar->GetBinContent(i);
      transmission_vs_e_logbin->SetBinContent(i, ratio);
    }
    
    double xs=999.;
    if(ratio>0.)xs=log(ratio)/(-1.*n_LAr);
    xsec_vs_e_logbin->SetBinContent(i,xs);
  }
  // the results can be found in ArtieObjects.root
  
  delete lardata; lardata = 0;
  delete gardata; gardata = 0;
  delete objmanager; objmanager = 0; // the destruct function will write all ROOT objects into ArtieObjects.root
}


