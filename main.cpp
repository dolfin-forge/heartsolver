// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.
//
// Modified by 
//   Anders Logg 2005. 
//   Matthias Aechtner 2008
//   Jeannette Spuhler, 2009
//
// First added:  2008
// Last changed: 2017-06-25
//
// A cG(1)cG(1) solver for the incompressible Navier-Stokes equations 
//
//     du/dt + u * grad u - nu * div grad u + grad p = f 
//     div u = 0

#include <fstream> 
#include <iomanip>
#include <stdlib.h>
#include <sys/time.h>

//#include <dolfin/mesh/Mesh.h>
//#include <dolfin/io/Checkpoint.h>
//#include <dolfin/parameter/parameters.h>
//#include <dolfin.h>

#include "init.h"


char DATA_DIR[256] = "/home/joelkro/repos/heart/heartsolver/patient_directory/v0/"; 
// char UMU_DATA_DIR[256];  

using namespace dolfin;

void alesolve(Mesh& mesh, Checkpoint& chkp, long& w_limit, 
    timeval& s_time, Mesh* structure_mesh)
{
  // do nothing
  BoundaryMesh boundary_mesh;
  boundary_mesh.init(mesh);
  MeshValues<size_t> sub_domains_facets(mesh, 2);
  sub_domains_facets=0;
  MeshValues<size_t> sub_domains_nodes(mesh, 0);
  sub_domains_nodes = 0;
}

int main(int argc, char* argv[])
{
  
  // Setup DOLFIN
  // we assume label.xml exists. RefinedSurfaceMesh.xml vertices' index with a marker (1=wall, 2=outflow, 3=inflow)
  dolfin_init(argc, argv); 
  
  timeval s_time;
  gettimeofday(&s_time, NULL);
  Checkpoint chkp;
  int iter = 0;
  long w_limit = 0;
  dolfin_set("Mesh read in serial", false);

  Mesh mesh;
  Mesh* structure_mesh;
  heartsolver_init(argc, argv, mesh, chkp, w_limit, iter, structure_mesh);

  const std::string output_format = dolfin_get<std::string>("output_format");  
  
  if(output_format == "vtk")
    dolfin_set("solution file name","solution.pvd");
  else if(output_format == "binary")
    dolfin_set("solution file name","solution.bin"); 

  //unicorn_solve(mesh, chkp, w_limit, s_time, iter, 0, 0, &alesolve);

  dolfin_finalize();
  return 0;
}
