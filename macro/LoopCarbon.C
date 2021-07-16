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

void LoopCarbon() {
	
	// Set style
	SetArtieStyle();
	
	// Print analysis parameters
	Parameters::PrintParameters();
	
	// Object manager
	//ObjectManager* objmanager = new ObjectManager();
	ObjectManager::Instance()->Initialize("output/C-Al_Object.root", "recreate");
	
	// Load carbon data
	ArtieData* carbondata = new ArtieData(); // liquid argon data
	for(int runNo=21023; runNo<21029; runNo++) {
	  TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
	  carbondata->AddFile(filename);
	}
	
	// Load alum data
	ArtieData* alumdata = new ArtieData(); // liquid argon data
	for(int runNo=21029; runNo<21051; runNo++) {
	  TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
	  alumdata->AddFile(filename);
	}
	
	// Load gaseous argon data
	ArtieData* gardata = new ArtieData(); // gaseous argon data
	for(int runNo=21014; runNo<21023; runNo++) {
	  TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
	  gardata->AddFile(filename);
	}
	
	// Load data to carbon analyzer
	Analyzer *carbonAna = new Analyzer(carbondata, "carbon"); // launch analyzer
	// Do analysis in a tree loop, and write the output objects into a ROOT file managed by ObjectManager 
	carbonAna->Execute(); // main analysis code
	
	// Load data to aluminium analyzer
	Analyzer *alumAna = new Analyzer(alumdata, "aluminium"); // launch analyzer
	// Do analysis in a tree loop, and write the output objects into a ROOT file managed by ObjectManager 
	alumAna->Execute(); // main analysis code
	
	// Load data to gas argon analyzer
	Analyzer *garAna = new Analyzer(gardata, "gar"); // launch analyzer
	// Do analysis in a tree loop, and write the output objects into a ROOT file managed by ObjectManager 
	garAna->Execute(); // main analysis code
	
	
  // the output histograms can be found in ArtieObjects.root
  ObjectManager::Instance()->Finalize(); // write objects and close file
  	
  // run summary
  cout<<"============== Run summary =============="<<endl;
  cout<<"Processed "<<carbondata->file_index<<" carbon files"<<endl;
  cout<<"Processed "<<alumdata->file_index<<" aluminium files"<<endl;
  cout<<"Processed "<<gardata->file_index<<" gas argon files"<<endl;
  cout<<"carbon total qbeam = "<<carbondata->total_qbeam<<endl;
  cout<<"aluminium total qbeam = "<<alumdata->total_qbeam<<endl;
  cout<<"gas argon total qbeam = "<<gardata->total_qbeam<<endl;
}


