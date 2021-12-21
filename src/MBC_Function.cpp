// Copyright (C) 2005 Johan Hoffman.
// Licensed under the GNU GPL Version 2.


// Modified by 
// Matthias Aechtner 2008
// Jeannette Spühler 2011-02-10
// Last changed: 2012-03-15

#include "MBC_Function.h"
#include "heart.h"
#include <ufc.h>


using namespace dolfin;
using namespace unicorn;

MBC_Function::MBC_Function(Mesh& mesh) : Function(mesh){
  mesh_ptr = &mesh;
}

void MBC_Function::eval(real* values, const real* p) const
{  
  //UFC ufc(form->form(), mesh(), form->dofmaps()); //TODO: invented index
  Cell non_const_cell(*mesh_ptr,0);	
  UFCCell ufc_cell(non_const_cell);
  size_t nsd = mesh_ptr->topology().dim(); 
  
  int d= non_const_cell.dim();
  for(int i = 0; i < d; i++)
    values[i] = 0.0;
  
  if((form->dofmaps())[0]->ufc().topological_dimension() != 12)
    error("error");

  std::size_t local_dim = non_const_cell.num_entities(0);
  real *w_block = new real[nsd * local_dim];
  std::vector<std::size_t> mbc_indices; //new std::size_t[nsd * local_dim];
  std::size_t *ip = &mbc_indices[0];   
  ufc_cell.update(non_const_cell);       //TODO:   
  std::vector<std::vector<std::size_t>> entity_indices;  
  (form->dofmaps())[0]->ufc().tabulate_dofs(ip, mbc_indices, entity_indices);            
  W->vector().get(w_block, nsd*local_dim , new std::size_t[nsd * local_dim]);
  std::size_t ri = 0;
  for (std::size_t i = 0; i < nsd; i++) { 
    for (VertexIterator n(non_const_cell); !n.end(); ++n){
      values[i]+=w_block[ri];
      ri++;
    }
    
  }
  
  for(std::size_t i = 0; i < non_const_cell.dim(); i++) {
    values[i] /= real(non_const_cell.num_entities(0));
  }
  
  
  delete[] w_block;
  

}

void MBC_Function::init(Function& W, Form& form) {
  this->W = &W;
  this->form = &form;
  mbc_indices=NULL;
 } 

