// Copyright (C) 2007 Murtazo Nazarov
// Licensed under the GNU LGPL Version 2.1.
//
// Existing code for Dirichlet BC is used
//
// Modified by Niclas Jansson, 2008-2010.
// 
// First added:  2007-05-01
// Last changed: 2010-01-21


#include <dolfin.h>
#include <dolfin/fem/UFC.h>
#include <dolfin/main/MPI.h>

#include "MeshBC.h"
#include <dolfin/fem/NodeNormal.h>

#include <cstring>
#include <map>

#define max(a,b) (a > b ? a : b) ;

using namespace dolfin;

//-----------------------------------------------------------------------------
MeshBC::MeshBC(std::string const& type, Mesh& mesh, SubDomain& sub_domain,
    MeshFunction<bool>& meshf_vertices, GenericVector* node_values)
  : BoundaryCondition(type, mesh, sub_domain), mesh(mesh),
    sub_domains(0), sub_domain(0), sub_domains_local(false),
    user_sub_domain(&sub_domain), meshf_vertices(meshf_vertices), As(0),
    row_block(0), zero_block(0), a1_indices_std::vector(0),
    boundary(0), cell_map(0), vertex_map(0), node_values(node_values)
{
 // Initialize sub domain markers
  init(sub_domain);
  
  sub_system = SubSystem(0);
}
//-----------------------------------------------------------------------------
MeshBC::~MeshBC()
{
  // Delete sub domain markers if created locally
  if ( sub_domains_local )
    delete sub_domains;
  
  if( As )
    delete As;
  
  if(a1_indices_std::vector)
    delete [] a1_indices_std::vector; 
  if(row_block)
    delete [] row_block;
  if(zero_block)
    delete [] zero_block;
  if(boundary)
    delete boundary;
}
//-----------------------------------------------------------------------------
void MeshBC::apply(GenericMatrix& A, GenericVector& b, 
		   const Form& form)
{
  apply(A, b, form.dofmaps()[1], form);
}
//-----------------------------------------------------------------------------
void MeshBC::apply(GenericMatrix& A, GenericVector& b, const GenericVector& x, const Form& form)
{
  apply(A, b, form.dofmaps()[1], form);
}
//-----------------------------------------------------------------------------
void MeshBC::apply(GenericMatrix& A, GenericVector& b, const GenericVector& x, const DofMap& dof_map,
		   const ufc::form& form)
{
  apply(A, b, dof_map, form);
}
//-----------------------------------------------------------------------------
void MeshBC::apply(GenericMatrix& A, GenericVector& b, 
			const DofMap& dof_map, const ufc::form& form)
{

}
//-----------------------------------------------------------------------------
void MeshBC::apply(GenericMatrix& A, GenericVector& b, const DofMap& dof_map, 
		   const Form& form)
{
  

  message("Applying MeshBC boundary conditions to linear system.");
  //  dolfin_set("output destination", "silent");
  /*  if(node_values)
    message("node values exits"); 
  else
  message("node values do not exists");   */

  UFC ufc(form);

  if(boundary == 0)  {
    boundary = &mesh.exterior_boundary();
//    if (boundary->num_cells()) 
//    {
//      cell_map = boundary->data().meshFunction("cell map");
//      vertex_map = boundary->data().meshFunction("vertex map");
//    }
  }    

  if(As == 0) {
        
    // Create data structure for local assembly data    

    const std::string la_backend = dolfin_get<std::string>("linear algebra backend");
    if(la_backend == "JANPACK") {
      As = new Matrix(A.size(0), A.size(1));    
      *(As->instance()) =  A;
      //      (*(As->instance())).down_cast<JANPACKMat>().dup(A);
    }
    else {
      As = new Matrix();    
      (*(As->instance())).down_cast<PETScMatrix>().dup(A);
    }
    
    if(MPI::size() > 1) {
      std::map<std::size_t, std::size_t> mapping;
      for(CellIterator c(mesh); !c.end(); ++c) {
	      ufc.cell.update(*c);
	      (form.dofmaps())[0].tabulate_dofs(ufc.dofs[0], ufc.cell);
	
	      for(std::size_t j = 0; j < (form.dofmaps())[0].local_dimension(); j++) 
	        off_proc_rows.insert(ufc.dofs[0][j]);
      }
      
      b.init_ghosted(off_proc_rows.size(), off_proc_rows, mapping);
    }

    row_block = new real[A.size(0)];
    zero_block = new real[A.size(0)]; 
    a1_indices_std::vector = new size_t[A.size(0)];
  }    
  
  // Copy global stiffness matrix into temporary one
  *(As->instance()) =  A;

  std::vector<size_t> nodes;
  size_t gdim = mesh.geometry().dim();
  size_t cdim = mesh.type().num_vertices(mesh.topology().dim());

  int d = mesh.topology().dim();

  std::size_t count = 0;    
  for (VertexIterator v(mesh); !v.end(); ++v) {
    if(meshf_vertices(*v))
    {
      
      Vertex vertex = *v;
      
      std::size_t node = vertex.index();     
      if(!mesh.distdata()[0].is_ghost(node) || MPI::size() == 1) {

	      Cell cell(mesh, (vertex.entities(d))[0]);
	
	      std::vector<size_t> cvi = cell.entities(0);
	      size_t ci = 0;
	      for(ci = 0; ci < cell.num_entities(0); ci++)
	      if(cvi[ci] == node)
	      break;
	
	      ufc.cell.update(cell);
	      (form.dofmaps())[0].tabulate_dofs(ufc.dofs[0], ufc.cell);
	
	
	      for(std::size_t i = 0; i < gdim; i++, ci+=cdim) 
	        nodes.push_back(ufc.dofs[0][ci]); 
	
	      applyMeshBC((Matrix&) A, *As, (Vector&) b, mesh, node, nodes); 
	      count++;   
	      nodes.clear();
      }
    }
  }
  
  // Apply changes in the temporary matrix
  As->apply();


  // Apply changes in the stiffness matrix and load vector
  A = *(As->instance());
  b.apply();

}
//-----------------------------------------------------------------------------
/*void MeshBC::init(SubDomain& sub_domain)
{
  // Create mesh function for sub domain markers on facets
  mesh.init(0);
  sub_domains = new MeshFunction<std::size_t>(mesh, 0);
  sub_domains_local = true;

  // Mark everything as sub domain 1
  (*sub_domains) = 1;
  
  // Mark the sub domain as sub domain 0
  sub_domain.mark(*sub_domains, 0);
}*/

//-----------------------------------------------------------------------------
void MeshBC::applyMeshBC(Matrix& A, Matrix& As, Vector& b, Mesh& mesh, 
			 size_t node, std::vector<size_t>& nodes)
{

  int nsdim = mesh.topology().dim();
  
  // Get number of nozero elements in the rows of A
  //FIXME implement nzmax in dolfin 0.8
  int nzm = A.size(0);

  // Now, we use node_type vector, which is defined for all nodes at the boundary:
  // node_type = 1: node at the surface; Apply slip BC as usual
  // node_type = 2: node at the edge; Apply slip BC in modified way using the secong normal which is tau_1
  // node_type = 3: node at the corner; Apply no slip BC, meening that u = 0 at this node
  
  // Note a2 is just index(a1) + N
  
  // define type of node, in 3D: 1 - surface; 2 - edge; 3 - corner; 
  //                      in 2D: 1 - surface; 2 - corner;
  
  size_t a1_ncols, a2_ncols, a3_ncols; 
  std::vector<real> a1, a2, a3;
  std::vector<size_t> a1_indices, a2_indices, a3_indices;
  a1_ncols = a2_ncols = a3_ncols = 0;

  A.getrow(nodes[0], a1_indices, a1); 
  a1_ncols = a1_indices.size();
  A.getrow(nodes[1], a2_indices, a2);

  a2_ncols = a2_indices.size();
  if (nsdim == 3) {
    A.getrow(nodes[2], a3_indices, a3);		  
    a3_ncols = a3_indices.size();
  }
  
  nzm = a1_ncols;
  memset(row_block, 0.0, nzm * sizeof(real));
  memset(zero_block, 0.0, nzm * sizeof(real));

  // Get RHS for the row node
  real l1, l2, l3;
  l3 = 0;
  l1 = b[nodes[0]];
  l2 = b[nodes[1]];
  if (nsdim == 3)
    l3 = b[nodes[2]];
    
  std::copy(a1_indices.begin(), a1_indices.end(), a1_indices_std::vector);

  // Apply no-slip for the node on the corner  in 3D and 2D
  if (true) {
    As.set(zero_block, 1, &nodes[0], static_cast<size_t>(a1_ncols), a1_indices_std::vector);
    As.set(zero_block, 1, &nodes[1], static_cast<size_t>(a1_ncols), a1_indices_std::vector);
    if(nsdim == 3) 
      As.set(zero_block, 1, &nodes[2], static_cast<size_t>(a1_ncols), a1_indices_std::vector);
    
    Aset(As, nodes[0], nodes[0], 1.0);
    Aset(As, nodes[1], nodes[1], 1.0);
    if(nsdim == 3)
      Aset(As, nodes[2], nodes[2], 1.0);

    if(node_values)
      {
	//  std::cout<<"value of boundary "<<(*node_values)[nodes[0]]<<" "<<(*node_values)[nodes[2]]<<std::endl; 
	
	bset(b, nodes[0], (*node_values)[nodes[0]]);
	bset(b, nodes[1], (*node_values)[nodes[1]]);
	if(nsdim == 3)
	  bset(b, nodes[2], (*node_values)[nodes[2]]);
      }
    else
      {
	//std::cout<<"node values set to zero"<<std::endl; 
	bset(b, nodes[0], 0.0);
	bset(b, nodes[1], 0.0);
	if(nsdim == 3)
	  bset(b, nodes[2], 0.0);    
      }
  }
}
//-----------------------------------------------------------------------------

