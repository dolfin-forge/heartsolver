// Copyright (C) 2010 Niclas Jansson.
// Licensed under the GNU LGPL Version 2.1.
//
// First added:  2010-03-23
// Last changed: 2010-03-23


#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <errno.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <unistd.h>
#include <dolfin.h>
#include "unicorn_config.h"
#include "UniParameters.h"
#include "init.h"

using namespace dolfin;
using namespace dolfin::unicorn;

//-----------------------------------------------------------------------------
void unicorn::unicorn_init(int& argc, char* argv[], Mesh& mesh,
			   Checkpoint& chkp, long& w_limit, int& iter, 
			   Mesh*& structure_mesh)
{
  dolfin_set("output destination","silent");
  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination","terminal");
  dolfin_init(argc, argv);
  message("Initializing Unicorn version %s.", UNICORN_VERSION);

  if( argc < 5 ) 
  {
    message("Usage: -p <parameters> [-m <mesh> -c <checkpoint>] [-i iteration] [-l <wall clock limit>] [-o <petsc arguments>] [-s <structure mesh>]");
    dolfin_finalize();
    exit(1);    
  }
  message("Running on %d %s", dolfin::MPI::size(), 
	  (dolfin::MPI::size() > 1 ? "nodes" : "node"));
  int c;
  //bool readInSerial = dolfin_get("Mesh read in serial");
  while( -1 != (c = getopt(argc,argv,"p:m:c:i:l:s:o:")))
  {
    switch(c)
    {
    case 'p': 
      UniParameters::parse_parameters(optarg);
      break;
    case 'm':
      mesh = Mesh(optarg);
      break;
    case 'c':
      //Checkpoint::MeshMap meshmap;
      //mesh = Mesh(optarg);
      //meshmap.insert({"mesh", &mesh});
      chkp.load(optarg, Checkpoint::MeshMap({"mesh", &mesh}));
      break;
    case 'i':
      iter = atoi(optarg);
      break;
    case 'o':
      break;
    case 'l':
      w_limit = atol(optarg);
      break;
    case 's':
      // Read in structure geometry (represented as a mesh of manageable size) in serial
      dolfin_set("Mesh read in serial",true);
      structure_mesh = new Mesh(optarg);
      //dolfin_set("Mesh read in serial",readInSerial);
      break;
    default:
      if(dolfin::MPI::rank() == 0)
        dolfin_set("output destination","terminal");      
      message("Unknown or missing argument");
      dolfin_finalize();
      exit(1);
      break;
    }
  }
  
  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination","terminal");  
  message("Global number of vertices: %d", 
	  (dolfin::MPI::size() > 1 ? mesh.num_global_vertices() : mesh.num_vertices()));
  message("Global number of cells: %d", 
	  (dolfin::MPI::size() > 1 ? mesh.num_global_cells() : mesh.num_cells()));
  dolfin_set("output destination","silent"); 
  
}
//-----------------------------------------------------------------------------
