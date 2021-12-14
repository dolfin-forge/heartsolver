// Copyright (C) 2007 Murtazo Nazarov
// Licensed under the GNU LGPL Version 2.1.
//
// Existing code for Dirichlet BC is used
//
// Modified by Niclas Jansson, 2008-2009.
//
// First added:  2007-05-01
// Last changed: 2010-05-09

#ifndef __MESHBC_H
#define __MESHBC_H

#include <set>
#include <dolfin.h>
#include <dolfin/fem/NodeNormal.h>



namespace dolfin
{
  class DofMap;
  class Function;
  class Mesh;
  class SubDomain;
  class Form;
  class GenericMatrix;
  class GenericVector;      
  class MeshBC : public BoundaryCondition
  {
  public:
    
    /// Create boundary condition for sub domain
    MeshBC(std::string const& type, Mesh& mesh, SubDomain& sub_domain, MeshValues<bool,Vertex,1>& meshf_vertices, GenericVector* node_values);
    
    /// Destructor
    ~MeshBC();
    
    /// Apply boundary condition to linear system
    void apply(GenericMatrix& A, GenericVector& b, const BilinearForm& form);
    
    void apply(GenericMatrix& A, GenericVector& b, const GenericVector& x, 
   const BilinearForm& form);
    
    
    
    
  private:
    
    void applyMeshBC(Matrix& A, Matrix& As, Vector&, Mesh& mesh, 
         size_t node, std::vector<size_t>& nodes);
    
    // Do: A(row,col) = value   using setblock not setvalue
    inline void Aset(Matrix& A, std::size_t row, std::size_t col, real value)
    { A.set(&value, 1, &row, 1, &col);};
    
    // Do: b(row) = value   using setblock not setvalue
    inline void bset(Vector& b, std::size_t row, real value) 
    { b.set(&value, 1, &row); };
    
    void apply(GenericMatrix& A, GenericVector& b, const DofMap& dof_map, 
   const BilinearForm& form);
    
    // The mesh
    Mesh& mesh;
    
    // Sub domain markers (if any)
    MeshFunction<std::size_t>* sub_domains;

    // Sub domain markers (if any)
    MeshValues<bool, Vertex, 1>& meshf_vertices;
    
    
    // True if sub domain markers are created locally
    bool sub_domains_local;
  
    
    int nzm;
    
    Matrix* As;
    
    int N_local;
    int N_offset;
    std::set<std::size_t> off_proc_rows;
    
    real *row_block;
    real *zero_block;
    size_t *a1_indices_array;
    
    BoundaryMesh* boundary;
    MeshFunction<std::size_t> *cell_map, *vertex_map;

    GenericVector* node_values;
    SubSystem sub_system;
  };
}


#endif
