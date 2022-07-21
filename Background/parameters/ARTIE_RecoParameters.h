#ifndef __ARTIERECOPARS_H
#define __ARTIERECOPARS_H

#include "TFile.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TH1.h"
#include "TH2.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TString.h"

#include <fstream>
#include <iostream>
#include <vector>

void SetARTIERecoParameters();

Double_t getEnergy(Double_t tof);
Double_t getEnergy0(Double_t tof);
Double_t getTOFToy(Double_t ene);
TGraphAsymmErrors *rebinXsec(TGraphAsymmErrors *g, Int_t rebin_factor);

#endif // __ARTIERECOPARS_H