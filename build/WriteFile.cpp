// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.
//
// Added by Jeannette Spuhler
//
// First added:  xxx
// Last changed: 2017-06-25
//
//The purpose of this file is to create necessary files for executing the simulation: 
// - heartsolver (executable), 
// - heart.h, 
// - submitfile, 
// - surface file xml.
//
// Compile it with MakefileWrite and run it in serial.
// run ./execute.sh
// 
// aprun -n 1 ./write heartorg.h(1) heart.h(2) path_to_folder(3) sample_start_systole(4) sample_end_systole(5) patient_name(6) submit.sh(7) path_to_parameter_files(8) project_ number(9) beta(10)
//e.g. for clinical evalution, 
// aprun -n 1 ./write heartorg.h heart.h /cfs/klemming/nobackup/s/spuhler/Beskow/heart-lv/clinical_evaluation/pat01/ 2 19 pat01 submitorg.h submit.sh parameters m.2017-10-80 1.0

#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <vector>
#include <dolfin.h>

using namespace std;
using namespace dolfin;

int main (int argc, char * argv[]) {

  for(int i = 0; i < argc; i++)
  {
    std::cout << argv[i] << std::endl;
  }

  string line;
  
  string heart_data_general(argv[1]);             // heartorg.h
  string heart_data_patient_specific(argv[2]);    // heart.h
  string patient_specific_directory(argv[3]);     // path_to_folder

  std::cout << heart_data_general << "\n" << heart_data_patient_specific << std::endl;

  string patient_specific_data_directory  = patient_specific_directory + "/data";

  //-----------------------------------------------------------------------------------------------------------------------
  //read in all time stamps
  
  ifstream heart_data_in(heart_data_general.c_str());
 
  string time_stamps_path = patient_specific_data_directory+ "/timestamps.txt";

  ifstream time_stamps(time_stamps_path.c_str());
  ofstream heart_data_out(heart_data_patient_specific.c_str());
 
  int linecounter = 0;

  if (heart_data_in.is_open())
  { 

    while (heart_data_in.good() ){
      getline (heart_data_in,line);
      
      heart_data_out << line << "\n";
    }
  }
  else
  {
   std::cout << "Unable to open file for the basic input"; 
  }
 
  std::vector<double> time_stamps_vec; 

  std::cout << "time_stamps_vec" << std::endl;

  if (time_stamps.is_open())
  {

    std::cout << "open" << std::endl;

    while (time_stamps.good() ){
      getline (time_stamps,line);
      linecounter += 1;
      time_stamps_vec.push_back(atof(line.c_str()));
    }
  }
  else
  {
    std::cout << "Unable to open time sample file"; 
  }

  for (std::vector<double>::iterator it = time_stamps_vec.begin() ; it != time_stamps_vec.end(); ++it)
    std::cout<<"number "<<*it<<std::endl; 
 
  //-----------------------------------------------------------------------------------------------------------------------
  //write heart.h  
  std::ostringstream folder; 
  folder << "static std::string UMU_DATA_DIR = " << "\"" << patient_specific_data_directory + "/" << "\"" << ";" << "\n"; 

  folder << "static const int NO_SAMPLES = " << linecounter-2 << ";" << "\n"; 

  folder << "static const double sample_times[NO_SAMPLES+1] = {"; 
  
  for (int k = 0; k < linecounter - 2; k++)
  {
    folder<<1000.0*(time_stamps_vec[k]-time_stamps_vec[0])<<" ,"; 
  }

  folder<<1000.0*(time_stamps_vec[linecounter-2]-time_stamps_vec[0])<<"};"<<"\n"; 
  
  folder<<"// systole start: "<<argv[4]<<"diastole start: "<<argv[5]<<"\n"; 
  //period of systole
  folder<<"static const double iso_sys_dia[2]= {"<<1000.0*(time_stamps_vec[atoi(argv[4])-1]-time_stamps_vec[0])<<", "<<1000.0*(time_stamps_vec[atoi(argv[5])-1]-time_stamps_vec[0])<<"};"<<"\n"; 

  folder<<"static const std::string SURFACENAME =\""<<argv[6]<<"-data"<<"\";"<<"\n"; 

  folder<<"#endif"<<"\n";
  heart_data_out<<folder.str(); 
  heart_data_in.close();

  return 0;
}
