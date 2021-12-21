// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.

//written by Matthias Aechtner (2008)
//modified by Jeannette Spuhler (2009-12-09)
//Last change: 2017-06-25

//Heart_Deformer.cpp adjust the volume mesh to the prescribed surface mesh. 
//The pumping movment is calculated with the help of surface meshes using cubic hermite interpolation. 

#include <iostream>
#include <fstream> 
#include <string>

#include <dolfin/mesh/MeshFunction.h>
#include <dolfin/mesh/entities/Vertex.h>
#include <dolfin/mesh/BoundaryMesh.h>


#include "heart.h"
#include "Heart_Deformer.h"
using namespace dolfin;
using namespace unicorn;

namespace hbf
{
	double h00(double t) {return 2*t*t*t - 3*t*t + 1;}
	double h10(double t) {return t*t*t - 2*t*t + t;}
	double h01(double t) {return -2*t*t*t + 3*t*t;}
	double h11(double t) {return t*t*t - t*t;}
}


Heart_Deformer::Heart_Deformer(Mesh& mesh, 
			       std::vector<MeshValues<double, Vertex,1>>& surf_mesh_funcs_dist, 
			       std::vector<MeshValues<double, Vertex, 1>>& velo_mesh_funcs_dist
			       ) : Mesh_Deformer(mesh) 
{
  surf_mesh_funcs = surf_mesh_funcs_dist;
  velo_mesh_funcs = velo_mesh_funcs_dist;
  for (int i = 0; i < NO_SAMPLES; ++i)
    intervals[i] = (sample_times[i+1] - sample_times[i])/1000.0; // now in seconds
}


Heart_Deformer::~Heart_Deformer()
{

}

void Heart_Deformer::Mupdate(real t, Function& boolbc, std::vector<Function*>& testmesh)
{
  //calculating the moment in phase
  
  real time_phase = (t*1000.0)/sample_times[NO_SAMPLES];
  time_phase = time_phase + 1e-7;
  int l=floor(time_phase);
  double ms_since_cycle_start = t*1000.0-l*sample_times[NO_SAMPLES]+1e-7;
  message("cycle %d", l);
 
  int m;
  int j;
  for(j = 0; j <= NO_SAMPLES && ms_since_cycle_start >= sample_times[j];
      ++j)
    ;
  --j;
  m = j + NO_SAMPLES;
   
  double alpha = (ms_since_cycle_start - sample_times[j])
    / (sample_times[j+1] - sample_times[j]);

  BoundaryMesh ib(mesh, BoundaryMesh::Type::exterior);
  MeshValues<std::size_t, Vertex, 1> vertex_map_boundary(ib); //TODO: = ib.data().meshFunction("vertex map");;
  real value = 0.0;
  std::size_t number = 1;
  std::size_t gi;
  real vertexvalue = 0.0;
  int k =10;
  
  for (VertexIterator v(ib); !v.end(); ++v){
    //Vertex vertex(mesh,  vertex_map_boundary[v->index()]);
    Vertex vertex(mesh,  v->index());
    //gi=(mesh.distdata().get_global(vertex.index(),0));    //TODO: 
    boolbc.vector().get(&value, number,&gi);
    if(value>0.0){
      if(!mesh.distdata()[DIM].is_ghost(vertex.index())){
 	for (int i = 0; i < DIM; ++i) {
	  vertex.x()[i] = (hbf::h00(alpha) * *(surf_mesh_funcs.at(DIM*((m  )%NO_SAMPLES)+i)[vertex.index()])
    
	    + hbf::h01(alpha) * *(surf_mesh_funcs[DIM*((m+1)%NO_SAMPLES)+i][vertex.index()])
      
	    + hbf::h10(alpha) * *(velo_mesh_funcs[DIM*((m  )%NO_SAMPLES)+i][vertex.index()])
      * intervals[j]
				 + hbf::h11(alpha) * *(velo_mesh_funcs[DIM*((m+1)%NO_SAMPLES)+i][vertex.index()])
          * intervals[j]);
	  testmesh[i]->vector().set(&vertex.x()[i], number,&gi);

	}
      }
    }
  }

  for (int l = 0; l<DIM; l++){
    testmesh[l]->vector().apply();
    testmesh[l]->sync();
  }  

  //communicate the new position of the boundary vertices
  for (VertexIterator v(ib); !v.end(); ++v){
    Vertex vertex(mesh,  v->index());
    //gi=(mesh.distdata().get_global(vertex.index(),0));
    boolbc.vector().get(&value, number,&gi);
    if(value){
      if(mesh.distdata()[DIM].is_ghost(vertex.index())){
   	for (int i = 0; i < DIM; ++i) {
	  testmesh[i]->vector().get(&vertexvalue, number,&gi);
	  vertex.x()[i] = vertexvalue;
	}
      }
    }
  }
}
