#ifndef __ARTIEPARS_H
#define __ARTIEPARS_H

#include "TFile.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1.h"
#include "TH2.h"
#include "TMath.h"
#include "TString.h"

#include <fstream>
#include <iostream>
#include <vector>

void SetARTIEParameters(TString type = "NORM");

Double_t getTotInRange(TH1D *h, Double_t min, Double_t max);
Double_t getTOF(Double_t E, Double_t L);
void setUpXsecParameters(Int_t n, vector<Double_t> f, vector<TGraph *> g);
Double_t getXsec(Double_t ene);
void SetLANLModerator();
void SetLANLBeamProfile();

#endif // __ARTIEPARS_H