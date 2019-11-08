/*************************************************************************
    > File Name: ObjectManager.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#define ObjectManager_cxx
#include "ObjectManager.h"

void ObjectManager::Initialize() {
	// create a root file to store the fHistograms
	fFile = new TFile("ArtieObjects.root","recreate");	
}

void ObjectManager::Execute() {
	// 
}

void ObjectManager::Finalize() {
	fFile->cd();
	for(int i=0; i<fObjects.size();i++) {
	  fObjects.at(i)->Write();
	  delete fObjects.at(i); fObjects.at(i) = 0;
	}
	fFile->Write();
	fFile->Close();
	delete fFile; fFile = 0;
	
}

void ObjectManager::Push(TObject* object) {
  fObjects.push_back(object);	
}

TObject* ObjectManager::FindObject(TString name) {
  if(fObjects.size()>0) {
  	for(int i=0; i<fObjects.size(); i++)	{
    	if(fObjects.at(i)->GetName() == name) return fObjects.at(i);
    }
  }
  else {
  	cout<<"Object "<<name<<" not found!"<<endl;
  	return 0;  
  }
  return 0;
}
