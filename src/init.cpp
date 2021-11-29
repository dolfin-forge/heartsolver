#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>

#include "init.h"
#include "UniParameters.h"

using namespace dolfin;

void heartsolver_init(int& argc, char* argv[], Mesh& mesh,
			   Checkpoint& chkp, long& w_limit, int& iter, 
			   Mesh*& structure_mesh)
{
  dolfin_set("output destination","silent");
  if(dolfin::MPI::rank() == 0)
    dolfin_set("output destination","terminal");
  dolfin_init(argc, argv);

  if( argc < 5 ) 
  {
    message("Usage: -p <parameters> [-m <mesh> -c <checkpoint>] [-i iteration] [-l <wall clock limit>] [-o <petsc arguments>] [-s <structure mesh>]");
    dolfin_finalize();
    exit(1);    
  }
  message("Running on %d %s", dolfin::MPI::size(), 
	  (dolfin::MPI::size() > 1 ? "nodes" : "node"));

  int c;
  while( -1 != (c = getopt(argc,argv,"p:m:c:i:l:s:o:")))
  {
    switch(c)
    {
    case 'p': 
      dolfin::UniParameters::parse_parameters(optarg);
      break;
    case 'm':
      mesh = Mesh(optarg);
      break;
    case 'c':
      //chkp.load(optarg, *mesh);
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
      break;
    default:
      if( dolfin::MPI::rank() == 0)
        dolfin_set("output destination","terminal");      
      message("Unknown or missing argument");
      dolfin_finalize();
      exit(1);
      break;
    }
  }
  
  if( dolfin::MPI::rank() == 0)
    dolfin_set("output destination","terminal");  
  message("Global number of vertices: %d", mesh.num_vertices());
  message("Global number of cells: %d", mesh.num_cells());
  dolfin_set("output destination","silent"); 
  
}