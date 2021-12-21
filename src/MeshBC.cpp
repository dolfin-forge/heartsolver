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
#include <dolfin/main/MPI.h>

#include "MeshBC.h"
#include <dolfin/fem/NodeNormal.h>

#include <cstring>
#include <map>

#define max(a,b) (a > b ? a : b) ;

using namespace dolfin;

//-----------------------------------------------------------------------------
MeshBC::MeshBC(std::string const& type, Mesh& mesh, SubDomain& sub_domain, MeshValues<bool,Vertex,1>& meshf_vertices, GenericVector* node_values)
  : BoundaryCondition(type, mesh, sub_domain), meshf_vertices(meshf_vertices), node_values(node_values), mesh(mesh), sub_system()
{
}
//-----------------------------------------------------------------------------
MeshBC::~MeshBC()
{
  // Delete sub domain markers if created locally
}
//-----------------------------------------------------------------------------
void MeshBC::apply(GenericMatrix& A, GenericVector& b, 
		   const BilinearForm& form)
{
  BoundaryCondition::apply(A, b, form, sub_system);
}
//-----------------------------------------------------------------------------
void MeshBC::apply(GenericMatrix& A, GenericVector& b, const GenericVector& x, const BilinearForm& form)
{
 // only because it was pure virtual
}
//-----------------------------------------------------------------------------

void MeshBC::sync(Time const& t) 
{

}