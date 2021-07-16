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

void TimeCutEvents(int runNo,  TString runType) {
	
	// Set style
	SetArtieStyle();
	
	// Print analysis parameters	
	Parameters::PrintParameters();
	
	// Create data object
	ArtieData* data = new ArtieData(); 
	
	// Add file
	//TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
	TString filename = Form("../stage0_root/S0Run_%d_100ns_CW_0ns_CBT_0ns_DEBT.root", runNo);	
	Bool_t status = data->AddFile(filename, runNo);
	if(!status) return;
	
	// Object manager
	ObjectManager::Instance()->Initialize(Form("../stage1_processed/Run_%d_output_L1.root", runNo), "recreate");
	
	// Load data to analyzer
	Analyzer *Ana = new Analyzer(data, runType); // launch analyzer
	// Do analysis in a tree loop, and write the output objects into a ROOT file managed by ObjectManager 
	Ana->Execute(); // main analysis code	
	
  // the output histograms can be found in ArtieObjects.root
  ObjectManager::Instance()->Finalize(); // write objects and close file
  	
  // run summary
  //cout<<"============== Run summary =============="<<endl;
  //cout<<"Processed "<<data->file_RunNumbers.size()<<" files"<<endl;
  cout<<"Total qbeam = "<<data->total_qbeam<<endl;
}


