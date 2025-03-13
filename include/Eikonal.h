//written by Jeannette Spühler 2013
//First added:  2013-05-31
#ifndef __EIKONAL_H
#define __EIKONAL_H

namespace dolfin
{
  namespace unicorn {
    class Eikonal{
    public:
      Eikonal(Mesh& mesh, MeshFunction<dolfin::uint>&);
      ~Eikonal();
      void init(Mesh&, MeshFunction<bool>&, Point& midpoint, bool&);
      void calculate_distance(Mesh& mesh, Function& F);
      real calculate_point(Point& p);
      void computeStabilization(Mesh& mesh, Vector& d1vector);
      void setParameters();
      void shift(Function& U, Function& U0);
    
    private:
      Form* a;
      Form* L;
      uint *indices;
      Function U; 
      Function U0;
      Function* f;
      Function* bcf;
      Function d1;
      Vector d1x;
      Vector dotx;
      Vector x;
      Vector x0;
      Vector dx;
   
      MeshFunction<dolfin::uint>* sub_domains_facets;
      Matrix* J;
      bool reset_tensor;
      KrylovSolver* ksolver;
      Assembler* assembler;
      DirichletBC *bc;
      File file;
    };
  }

}

#endif
