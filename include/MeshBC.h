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
    MeshBC(std::string const& type, Mesh& mesh, SubDomain& sub_domain,
        MeshFunction<bool>& meshf_vertices, GenericVector* node_values = NULL);
    
    /// Destructor
    ~MeshBC();
    
    /// Apply boundary condition to linear system
    void apply(GenericMatrix& A, GenericVector& b, const Form& form);
    
    void apply(GenericMatrix& A, GenericVector& b, const GenericVector& x, 
   const DofMap& dof_map, const ufc::form& form); 
    
    void apply(GenericMatrix& A, GenericVector& b, const GenericVector& x, 
   const Form& form);
    
    
    
    
  private:
    
    void applyMeshBC(Matrix& A, Matrix& As, Vector&, Mesh& mesh, 
<<<<<<< HEAD
         size_t node, std::vector<size_t>& nodes);
=======
         std::size_t node, Array<std::size_t>& nodes);
>>>>>>> ea8f63f8576ba99902367fe117ca18713096d616
    
    // Do: A(row,col) = value   using setblock not setvalue
    inline void Aset(Matrix& A, std::size_t row, std::size_t col, real value)
    { A.set(&value, 1, &row, 1, &col);};
    
    // Do: b(row) = value   using setblock not setvalue
    inline void bset(Vector& b, std::size_t row, real value) 
    { b.set(&value, 1, &row); };
    
    
    // Initialize sub domain markers    
    void init(SubDomain& sub_domain);
    
    
    void apply(GenericMatrix& A, GenericVector& b, const DofMap& dof_map, 
   const ufc::form& form);
    
    
    void apply(GenericMatrix& A, GenericVector& b, const DofMap& dof_map, 
   const Form& form);
    
    // The mesh
    Mesh& mesh;
    
    // Sub domain markers (if any)
    MeshFunction<std::size_t>* sub_domains;

    // Sub domain markers (if any)
    MeshFunction<bool>& meshf_vertices;
    
    // The sub domain
    std::size_t sub_domain;
    
    // True if sub domain markers are created locally
    bool sub_domains_local;
    
    // Sub system
    SubSystem sub_system;
    
    // User defined sub domain
    SubDomain* user_sub_domain;
    
    int nzm;
    
    Matrix* As;
    
    int N_local;
    int N_offset;
    std::set<std::size_t> off_proc_rows;
    
    real *row_block;
    real *zero_block;
<<<<<<< HEAD
    size_t *a1_indices_std::vector;
=======
    std::size_t *a1_indices_array;
>>>>>>> ea8f63f8576ba99902367fe117ca18713096d616
    
    BoundaryMesh* boundary;
    MeshFunction<std::size_t> *cell_map, *vertex_map;

    GenericVector* node_values;
  };
}


#endif
