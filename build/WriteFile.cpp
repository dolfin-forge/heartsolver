// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.
//
// Added by Jeannette Spuhler
//
// First added:  xxx
// Last changed: 2017-06-25
//
//The purpose of this file is to create necessary files for executing the simulation: heartsolver (executable), heart.h, submitfile, surface file xml.
//Compile it with MakefileWrite and run it in serial.
//run ./execute.sh
// aprun -n 1 ./write heartorg.h(1) heart.h(2) path_to_folder(3) sample_start_systole(4) sample_end_systole(5) patient_name(6) submit.sh(7) path_to_parameter_files(8) project_ number(9) beta(10)
//e.g. for clinical evalution, 
//aprun -n 1 ./write heartorg.h heart.h /cfs/klemming/nobackup/s/spuhler/Beskow/heart-lv/clinical_evaluation/pat01/ 2 19 pat01 submitorg.h submit.sh parameters m.2017-10-80 1.0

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
  const char * readfilename = argv[1]; //heartorg.h
  const char * writefilename = argv[2]; //heart.h
  const char * folderfilename = argv[3]; //path_to_folder

  std::cout << readfilename << " " << writefilename << std::endl;

  //const char * readfilename_sub = argv[7];//submitorg.h
  const char * writefilename_sub = argv[7]; //submit.sh

  string s;
  stringstream ss;
  ss<<folderfilename; 
  ss>>s; 

  stringstream ff;
  string f;
  ff<<argv[6];
  ff>>f; 
  //-----------------------------------------------------------------------------------------------------------------------
  //read in all time stamps
  string pat_prefix =  s + "/" + f;
  string fs = pat_prefix +"-timestamsp.txt"; //clinical_evalution
  std::cout<<"path to time stamp folder: "<<fs<<std::endl; 
  ifstream myfile(readfilename);
  //  ifstream myfile_sub(readfilename_sub);

  ifstream textfile(fs.c_str());
  ofstream newfile(writefilename);
  ofstream newfile_sub(writefilename_sub);

  ostringstream buf_str;
  int k=0;
  int linenumber= 0;
  int linecounter = 0;

  if (myfile.is_open())
  { 

    while ( myfile.good() ){
      getline (myfile,line);
      newfile <<line<<"\n";
    }
  }
  else 
    std::cout << "Unable to open file for the basic input"; 

  std::vector<double> timestamps; 

  if (textfile.is_open())
  {

    while (textfile.good() ){
      getline (textfile,line);
      linecounter+=1;
      timestamps.push_back(atof(line.c_str()));
    }
  }
  else 
    std::cout << "Unable to open time sample file"; 

  for (std::vector<double>::iterator it = timestamps.begin() ; it != timestamps.end(); ++it)
    std::cout<<"number "<<*it<<std::endl; 
  //-----------------------------------------------------------------------------------------------------------------------
  //write heart.h  
  std::ostringstream folder; 
  folder << "static std::string UMU_DATA_DIR = " << "\"" << pat_prefix << "-endo/"<<"\"" << ";" << "\n"; 


  folder << "static const int NO_SAMPLES = " << linecounter-2 << ";" << "\n"; 

  folder << "static const double sample_times[NO_SAMPLES+1] = {"; 
  
  for (int k = 0; k < linecounter - 2; k++)
  {
    folder<<1000.0*(timestamps[k]-timestamps[0])<<" ,"; 
  }

  folder<<1000.0*(timestamps[linecounter-2]-timestamps[0])<<"};"<<"\n"; 
  
  folder<<"// systole start: "<<argv[4]<<"diastole start: "<<argv[5]<<"\n"; 
  //period of systole
  folder<<"static const double iso_sys_dia[2]= {"<<1000.0*(timestamps[atoi(argv[4])-1]-timestamps[0])<<", "<<1000.0*(timestamps[atoi(argv[5])-1]-timestamps[0])<<"};"<<"\n"; 

  folder<<"static const std::string SURFACENAME =\""<<argv[6]<<"-endo"<<"\";"<<"\n"; 

  folder<<"#endif"<<"\n";
  newfile<<folder.str(); 
  myfile.close();

  //-----------------------------------------------------------------------------------------------------------------------

  // write submit file
  uint N              = 5; 								// number of nodes
  uint ntaskspernode  = 32; 								// number of tasks per node
  uint n              = N*ntaskspernode; 	// total number of tasks

  std::ostringstream folder_sub; 
  folder_sub 	<< "#!/bin/bash -l"													<< "\n"; 
  folder_sub 	<< "#SBATCH -A " 								<< argv[9] 				<< "\n";  //project name
  folder_sub 	<< "#SBATCH -J " 								<< argv[6]				<< "\n";
  folder_sub 	<< "#SBATCH -t 24:00:00"												<< "\n"; 
  folder_sub 	<< "#SBATCH -N " 								<< N 					<< "\n"; 
  folder_sub 	<< "#SBATCH --ntasks-per-node=" << ntaskspernode 	<< "\n"; 
  folder_sub 	<< "#SBATCH -n " 								<< n  						<< "\n"; 
  folder_sub 	<< "#SBATCH -e error_file.e" 											<< "\n"; 
  folder_sub 	<< "#SBATCH -o output_file.o"											<< "\n"; 

  folder_sub 	<< "aprun -n " << n << " ./heartsolver -m "<< argv[6]<<"-endo/VolumeMesh.xml -p "<<argv[8]<<"> log 2>&1"<<"\n"; 
  folder_sub 	<< "#aprun -n " << n << " ./heartsolver -c iter_0/primal0 -p "<<argv[8]<<"> log 2>&1"<<"\n"; 
  newfile_sub << folder_sub.str(); 

  //  myfile_sub.close();

  //-----------------------------------------------------------------------------------------------------------------------

  //create surface file (marking different areas for outflow, inflow etc)
  Mesh mesh(pat_prefix + "-endo/RefinedSurfaceMesh.xml"); 
  std::cout << "size of mesh " << mesh.numCells() << std::endl; 

  MeshFunction<int> cellfunction(mesh, 2);
  cellfunction = 100;

  string file_lbl = pat_prefix + "-endo-label-ellipse.lbl"; 

  std::cout<<"label name "<< file_lbl<<std::endl; 
  const char *cstr = file_lbl.c_str();
  std::ifstream off(cstr);
  if (!off.is_open())
  {
    dolfin::error("Unable to open file.");
  }
  std::string line_lbl;

  bool comment = true;
  uint counter = 0; 
  std::getline(off, line_lbl);

  while (!off.eof())
  {
    std::getline(off, line_lbl);
    if(counter < mesh.numCells()) // FIXME: improve (frida)
      cellfunction.set(counter, atoi(line_lbl.c_str())); 
    counter ++;
  }

  std::cout << "aaa" << std::endl;
  std::cout << "label" << pat_prefix +"-endo/" + f + "-endo-label.xml" << std::endl; 

  std::cout << "before" << std::endl;
  File test(pat_prefix +"-endo/"+f+"-endo-label.xml"); 

  test << cellfunction; 
  std::cout << "after";
  //-----------------------------------------------------------------------------------------------------------------------
  //create parameter files
  ofstream myfile_parameter("parameters");
  std::ostringstream parameter_file;
  parameter_file<<"1 adapt_iter - number of adaptive iterations"<<"\n";
  parameter_file <<"binary output_format - otherwise: pvd output format, binary"<<"\n";
  parameter_file<<"0.1 adapt_tol - in HeartSolver used to define cfl number"<<"\n";
  parameter_file<<atof(argv[10])<<" beta - in HeartSolver used to define if simulation starts with systole (1.0) or diastole (0.0)"<<"\n";
  myfile_parameter<<parameter_file.str();

  return 0;
}
