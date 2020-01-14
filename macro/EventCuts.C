/*************************************************************************
    > File Name: EventCuts.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#define EventCuts_cxx

#include "EventCuts.h"

static EventCuts* fgEventCuts = 0;

EventCuts* EventCuts::Instance()
{
  if( !fgEventCuts ){
    fgEventCuts = new EventCuts();
  }
  return fgEventCuts;
}

void EventCuts::Initialize() {
	LoadNeutronGate();	
	//LoadRetriggerGate();
	LoadRegionofinterest();
}

void EventCuts::Finalize() {
  if(fNeutron_Gate!=0) {
  	delete fNeutron_Gate; fNeutron_Gate = 0;
  }	
  if(fRetrigger_Gate!=0) {
  	delete fRetrigger_Gate; fRetrigger_Gate = 0;
  }	
}

void EventCuts::AddCut(bool cut) {
  fCuts.push_back(cut);	
}

// This function applies all the cuts and return "false" or "true"
bool EventCuts::CutEvent(ArtieData* evt, Int_t runNo) {
	// clean cuts
	Instance()->fCuts.clear();
	
  bool c1 = (evt->det_flag == 23); Instance()->AddCut(c1); // select coincidence events (if a simple cut)
  //bool c2 = (evt->islow2>10000 && evt->islow2<42000 && evt->ifast2>7000 && evt->ifast2<26000); Instance()->AddCut(c2); // charge cut
  //bool c3 = (evt->islow3>10000 && evt->islow3<42000 && evt->ifast3>7000 && evt->ifast3<26000); Instance()->AddCut(c3); // charge cut  
  bool c4 = Check_Neutron(evt); Instance()->AddCut(c4); // select neutrons (if need a function)
  //bool c5 = Check_Retrigger(evt); Instance()->AddCut(c5); // select normal triggers
  
  // apply all cuts
  bool allcuts = 1;
  for(int i=0; i<Instance()->fCuts.size(); i++) {
    allcuts = allcuts && Instance()->fCuts.at(i);	
  }
  
  // return "and" of all cuts
  return allcuts;
}

// Select neutron events using 2D distribution of "islow vs ifast"
bool EventCuts::Check_Neutron(ArtieData* evt) {
	double islow = (evt->islow2 + evt->islow3)/2;
	double ifast = (evt->ifast2 + evt->ifast3)/2;
  if(!fNeutron_Gate->IsInside(islow, ifast)) {
		return 0;
	}
	return 1;
}

// Cut retrigger events
bool EventCuts::Check_Retrigger(ArtieData* evt) {
	bool IsNormalTrigger2 = 1;
	bool IsNormalTrigger3 = 1;
	double dt2 = evt->timestamp2 - evt->last_timestamp[0];
	double dt3 = evt->timestamp2 - evt->last_timestamp[1];
	double ratio2 = evt->islow2/evt->last_islow[0];
	double ratio3 = evt->islow3/evt->last_islow[1];
//  if(!fRetrigger_Gate->IsInside(dt2, ratio2)) {
//		IsNormalTrigger2 = 0;
//	}
//	if(!fRetrigger_Gate->IsInside(dt3, ratio3)) {
//		IsNormalTrigger3 = 0;
//	}
  if(ratio2<0.3) IsNormalTrigger2 = 0;
  if(ratio3<0.3) IsNormalTrigger3 = 0;
	return IsNormalTrigger2&&IsNormalTrigger3;
}

bool EventCuts::CutScalerTimeStamp(ArtieData* evt, Int_t runNo) {
	if(fRoimap.empty()) {
	  cout<<"Scaler time stamp cut not loaded"<<endl;
	  return 1;
	}
	std::map<int, std::vector<Regionofinterest>>::iterator iter;
	iter = fRoimap.find(runNo);
	if (iter == fRoimap.end()) {
    cout << "not find the cut for Run "<< runNo << endl;
    return 1;	
  }
	int nCuts = fRoimap[runNo].size();
	bool okay = 0;
	for(int i=0;i<nCuts;i++) {
	  //cout<<runNo<<", "<<fRoimap[runNo].at(i).low<<", "<<fRoimap[runNo].at(i).high<<", "<<evt->scaler_timestamp<<endl;	
	  bool cut = (evt->scaler_timestamp>fRoimap[runNo].at(i).low) && (evt->scaler_timestamp<fRoimap[runNo].at(i).high);
	  okay = okay || cut;
	}
  return okay;
}

void EventCuts::LoadNeutronGate() {
	// open neutron gate file
	TString filename = "../Gates/Neutron.dat";
  ifstream neutroncutin(filename);
  int npoints = 0;
  if(neutroncutin.is_open()) {
    while(!neutroncutin.eof()){
      neutroncutin  >> fx_neutroncut[npoints] >> fy_neutroncut[npoints];
      npoints++;
      if(neutroncutin.eof()) break;
    }
    neutroncutin.close();
    fNeutron_Gate = new TCutG("Neutron_Gate",npoints,fx_neutroncut,fy_neutroncut);  
    ObjectManager::Instance()->Push(fNeutron_Gate); 
    cout<<"Neutron PI Cut " << filename<< "Loaded"<<endl;
  }
  else {
    cout<<"Failed to Load Neutron PI Cut " << filename <<endl;;
  }
}

void EventCuts::LoadRetriggerGate() {
	// open retrigger gate file
	TString filename = "../Gates/Retrigger.dat";
  ifstream triggercutin(filename);
  int npoints = 0;
  if(triggercutin.is_open()) {
    while(!triggercutin.eof()){
      triggercutin  >> fx_retriggercut[npoints] >> fy_retriggercut[npoints];
      npoints++;
      if(triggercutin.eof()) break;
    }
    triggercutin.close();
    fRetrigger_Gate = new TCutG("Retrigger_Gate",npoints,fx_retriggercut,fy_retriggercut);  
    ObjectManager::Instance()->Push(fRetrigger_Gate); 
    cout<<"Retrigger PI Cut " << filename<< "Loaded"<<endl;
  }
  else {
    cout<<"Failed to Load Retrigger PI Cut " << filename <<endl;;
  }
}

// Create new functions like CutArgon() to define more cut combos

// Load hand-selected region of interests
void EventCuts::LoadRegionofinterest() {
	cout<<"Loading hand-selected region of interests"<<endl;
	// open file
	TString filename = "../Gates/Scaler.dat";
  ifstream scalercutin(filename);
  int runNo = 0, runNo_last = 0;
  double low, high, value;
  struct std::vector<Regionofinterest> rois;
  if(scalercutin.is_open()) {
    while(!scalercutin.eof()){
      scalercutin  >> runNo >> low >> high >> value;
      struct Regionofinterest roi = {.low=low,.high=high, .value = value};  
      if(runNo_last == 0) {
      	runNo_last = runNo;
      }
      if(runNo == runNo_last) {
        rois.push_back(roi);	
      }
      else {
        fRoimap[runNo_last] = rois;	
//        for(int i=0;i<rois.size();i++) {
//        	cout<<runNo_last<<", "<<rois.at(i).low<<", "<<rois.at(i).high<<endl;
//        }
        fRoimap[runNo_last] = rois;
        rois.clear();
        rois.push_back(roi);
        runNo_last = runNo;
      }
      if(scalercutin.eof()) {
        break;
      }
    }
    scalercutin.close();
  }
  else {
    cout<<"Failed to Load Neutron PI Cut " << filename <<endl;;
  }
	cout<<"Region of interests loaded"<<endl;
	
//  Debug	
//	int runNo2 = 20852;
//	int nCuts = fRoimap[runNo2].size();
//	cout<<"nCuts = "<<nCuts<<endl;
//	for(int i=0;i<nCuts;i++) {
//	  cout<<runNo2<<", "<<fRoimap[runNo2].at(i).low<<", "<<fRoimap[runNo2].at(i).high<<endl;	
//	}
}