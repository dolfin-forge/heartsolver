#include "init.h"
#include "UniParameters.h"


using namespace dolfin;

void heartsolver_init(int& argc, char* argv[], Mesh& mesh,
			   Checkpoint& chkp, long& w_limit, int& iter, 
			   Mesh*& structure_mesh)
{
  dolfin_set("output destination","silent");
  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination","terminal");
  dolfin_init(argc, argv);

  if( argc < 5 ) 
  {
    message("Usage: -p <parameters> [-m <mesh> -c <checkpoint>] [-i iteration] [-l <wall clock limit>] [-o <petsc arguments>] [-s <structure mesh>]");
    dolfin_finalize();
    exit(1);    
  }
  message("Running on %d %s", dolfin::MPI::numProcesses(), 
	  (dolfin::MPI::numProcesses() > 1 ? "nodes" : "node"));
  int c;
  bool readInSerial = dolfin_get("Mesh read in serial");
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
      chkp.restart(optarg);  
      chkp.load(mesh);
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
      dolfin_set("Mesh read in serial",readInSerial);
      break;
    default:
      if(dolfin::MPI::processNumber() == 0)
        dolfin_set("output destination","terminal");      
      message("Unknown or missing argument");
      dolfin_finalize();
      exit(1);
      break;
    }
  }
  
  if(dolfin::MPI::processNumber() == 0)
    dolfin_set("output destination","terminal");  
  message("Global number of vertices: %d", 
	  (dolfin::MPI::numProcesses() > 1 ? mesh.distdata().global_numVertices() : mesh.numVertices()));
  message("Global number of cells: %d", 
	  (dolfin::MPI::numProcesses() > 1 ? mesh.distdata().global_numCells() : mesh.numCells()));
  dolfin_set("output destination","silent"); 
  
}