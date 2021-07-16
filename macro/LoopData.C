/*************************************************************************
    > File Name: MainAnalysis.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#include "ArtieStyle.C"
#include "ArtieData.C"
#include "Parameters.C"
#include "ObjectManager.C"
#include "EventCuts.C"
#include "Analyzer.C"

#include <iostream>
#include <vector>

void LoopData() {
	
	// Set style
	SetArtieStyle();
	
	// Print analysis parameters	
	Parameters::PrintParameters();
	
	// Object manager
	//ObjectManager* objmanager = new ObjectManager();
	ObjectManager::Instance()->Initialize("output/ArgonObject.root", "recreate");
	
	// Load liquid argon data
	ArtieData* lardata = new ArtieData(); // liquid argon data
	for(int runNo=20831; runNo<20853; runNo++) {
	  TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
	  lardata->AddFile(filename);
	}
	
	// Load gaseous argon data
	ArtieData* gardata = new ArtieData(); // gaseous argon data
	for(int runNo=20855; runNo<20865; runNo++) {
	  TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
	  gardata->AddFile(filename);
	}
	
	// Load data to liquid argon analyzer
	Analyzer *larAna = new Analyzer(lardata, "lar"); // launch analyzer
	// Do analysis in a tree loop, and write the output objects into a ROOT file managed by ObjectManager 
	larAna->Execute(); // main analysis code
	
	// Load data to gas argon analyzer
	Analyzer *garAna = new Analyzer(gardata, "gar"); // launch analyzer
	// Do analysis in a tree loop, and write the output objects into a ROOT file managed by ObjectManager 
	garAna->Execute(); // main analysis code
	
	
  // the output histograms can be found in ArtieObjects.root
  ObjectManager::Instance()->Finalize(); // write objects and close file
  	
  // run summary
  cout<<"============== Run summary =============="<<endl;
  cout<<"Processed "<<lardata->file_index<<" liquid argon files"<<endl;
  cout<<"Processed "<<gardata->file_index<<" gas argon files"<<endl;
  cout<<"liquid argon total qbeam = "<<lardata->total_qbeam<<endl;
  cout<<"gas argon total qbeam = "<<gardata->total_qbeam<<endl;
}


