/*************************************************************************
    > File Name: ObjectManager.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#define ObjectManager_cxx
#include "ObjectManager.h"

static ObjectManager* fgObjectManager = 0;

ObjectManager* ObjectManager::Instance() {
  if( !fgObjectManager ) {
    fgObjectManager = new ObjectManager();
  }
  return fgObjectManager;
}

void ObjectManager::Initialize(TString outputfile, TString opt) {
	// create a root file to store the fHistograms
	fFile = new TFile(outputfile, opt);	
}

void ObjectManager::Execute() {
	// 
}

void ObjectManager::Finalize() {
	if(fFile==NULL) return;
	fFile->cd();
	for(int i=0; i<fObjects.size();i++) {
	  fObjects.at(i)->Write();
	}
	fFile->Close();
	delete fFile; fFile = 0;	
}

void ObjectManager::Push(TObject* object) {
  fObjects.push_back(object);	
}

TObject* ObjectManager::FindObject(TString name) {
  if(fObjects.size()>0) {
  	for(int i=0; i<fObjects.size(); i++)	{
    	if(fObjects.at(i)->GetName() == name) {
    		cout<<"Found object "<<name<<endl;
    		return fObjects.at(i);
    	}
    }
  }
  else {
  	cout<<"Object "<<name<<" not found!"<<endl;
  	return 0;  
  }
  return 0;
}
