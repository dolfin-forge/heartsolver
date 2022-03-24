#include <fstream>
#include <map>
#include <ufc.h>

#include <dolfin/fem/UFC.h>
#include <dolfin/fem/Form.h>
#include <dolfin/mesh/MeshFunction.h>
#include <dolfin/mesh/BoundaryMesh.h>

#include <NodeNormal.h>
#include <ErrorEstimate.h>
#include <TimeDependentPDE.h>
#include <ElasticSmoother.h>
#include <LaplacianSmoother.h>

#include "Mesh_Deformer.h"
#include "MBC_Function.h"
#include "heart.h"
#include "InflowProfile.h"

#ifndef __ALE_SOLVER_
#define __ALE_SOLVER_

namespace dolfin { 
  namespace unicorn {

    class ALESolver : public TimeDependentPDE
    {
      public:
        ALESolver(
        Mesh& mesh, 
        Function& velocity,
        Function& initial_velocity,
            Array <BoundaryCondition*>& bc_mom,
            Array <BoundaryCondition*>& bc_con,
            Function& body_force,
            real viscosity, real density,
            real total_time, real time_step_size,
            Mesh_Deformer& mesh_deformer, 
            MBC_Function& bcf_mom_wall, 
            MBC_Function& bcf_mom_in, 
            BoundaryMesh& boundary_mesh,
            dolfin::uint& fix_point,
            dolfin::uint& , 
            Function& ,
            Function&,
            real*,
            Checkpoint& chkp,
            real& mass_flow_rate, 
            MeshFunction<dolfin::uint>& sub_domains_facets, 
            dolfin::uint& mitral_point, 
            dolfin::uint& mitral_point_core, 
            real&, 
            real&,
            InflowProfile &inflow_profile,
            MeshFunction<int>& int_solid_cells,
            MeshFunction<bool>& solid_vertices);
        ~ALESolver();

        int sample;
        int stepping;
        int phase;
        Mesh mesh_copy;
        real total_volume_ale;

        std::vector<real> obs_pos, obs_velo, space_shift, new_obs_pos, n_core,n_core_inflow;
        //Smoothing the mesh with ElasticSmoother and LaplacianSmoother
        void smoothMesh(bool adaptive);
        //Deforming the mesh according LaplacianSmoother
        void deform(Function& X);
        // Copy mesh coordinates into X array/function
        void computeX(Function& X);

      protected:
        //Computing the inverse of volume
        void ComputeVolInv(Mesh&, Function&);	
        void preparestep();
        void prepareiteration();
        void save(Function&, real);
        virtual void setParameters();
        //Calculating hmin
        void GetMinimumCellSize(Mesh&, real&);
        //Defining the dofs map according the forms
        void definedofs(Form& );
        //Computing alpha for marking the domains for different boundary conditions
        void computeAlpha(MeshFunction<dolfin::uint>& );
        //Computing the time derivative
        void ComputeTimeDerivative(Mesh& mesh, Function& w, Function& w0, real k, Function& dtw);
        //Saving the coordinates for communicatin in parallel
        void savecoordinates(Mesh& , std::vector<Function*>&);
        //Checking if a core contains the outflow domain
        void containsoutflow(Mesh&, bool& , real*, uint&, real&);

        // Center of mass of the triangles marked as inflow triangles
        void computeInflowCenter(real inflow_center[3]); 

        Array <BoundaryCondition*>& bc_mom;
        Array <BoundaryCondition*>& bc_con;
        Function& U; // fluid velocity
        Function W; // mesh velocity

        uint nsd, local_dim; 
        real total_area;

      private:
        //Computing the mesh velocity
        void computeW();
        void computeS();

        void computeW0(Function&);
        //Integrate coordinates
        void computeXinc();
        //deform solid coordinates
        void deform_solid(Function&);
        //Computing the pressure
        void computeP();
        //Shifting the function for time stepping
        void shift();
        void u0();
        //Computing the stabilization
        void computeStabilization(Mesh&, Function&, Function&, 
            real, real, Vector&, Vector&, Vector&);
        //Computing the mean of a function
        void computeMean(Mesh&, Function&, Function&);
        //Shifting the velocity for calculating the relative velocity
        void positionshift(Function& , Function&, std::vector<real>&);

        real nu;
        real Presnorm;

        Function P; // pressure
        //Function alpha;
        Function Uc;
        Function Um;
        Function Wm;
        Function Fake;
        Function U0;
        Function W0;
        Function d1;
        Function d2;
        Function d3;
        Function* kf;
        Function volume;
        Function normal_ale; // normal vectorto heart boundary
        Function rho;
        Function Xtmp;
        Function Xtmp2;
        Function X0;
        Function X;
        Function alesurface;
        Function alebool;
        Function phi;
        Function mu; 
        Function Xinc; 
        Function Xtmp1;
        Function Ela;
        Function S;
        Function S0;
        Function Sdot;
        Function Sdot0;
        Function Stmp;
        Function Sresidual;

        Vector boolvec;
        Vector surfacevec;
        Vector X0x, Xx;
        Vector U0x, W0x, dtux;
        Vector Px;
        Vector Wx;
        Vector Wmx;
        Vector Umx;
        Vector d1x;
        Vector d2x;
        Vector d3x;
        Vector kfx;
        Vector volumex;
        Vector normalx;
        Vector indicatorx;
        Vector Xtmpx, Xtmp2x;
        Vector motionx;
        Vector ALEx, ALEmx;
        Vector Presidual;
        Vector Uevalmeanx,Uevalx;
        Vector Alphax;
        Vector Pb;
        Vector nux;
        Vector Elax; 
        Vector phix;
        Vector mux; 
        Vector Xincx;
        Vector Xtmp1x;
        Vector Sx;
        Vector S0x;
        Vector Sdotx;
        Vector Sdot0x;
        Vector Stmpx;
        Vector Sresidualx;
    
        Matrix PM;
        Matrix M;

        Form* a;
        Form* aC;
        Form* LC;
        Form* MeanP;
        Form* L;
        Form* aS;
        Form* LS;

        File pfile;
        File afile;
        std::ofstream VariableFile;
        std::ofstream UapexFile;			
        std::ofstream UoutflowFile;		
        std::ofstream UinflowFile;		
        std::ofstream forceFile;
        std::ofstream pressure_volume_File;
        std::ofstream mean_pressure_volume_File;
        std::ofstream energyFile;
        std::ofstream workFile;
        std::ofstream ofile;
        std::vector<std::pair<Function*, std::string> > output; // velocity and pressure

        MeshFunction<int> cell_b_marker;
        MeshFunction<int> cell_marker;
        MeshFunction<real> alpha_marker;
        MeshFunction<real> h0;
        MeshQuality qual;
        MeshFunction<bool> smoothed_cells;
        ElasticSmoother* smoother;
        LaplacianSmoother* lsmoother;
        MeshQuality* mqual;
        MeshFunction<bool> masked_vertices;
        MeshFunction<bool> solid_vertices;

        int smooth_counter;
        real mu_bar;

        NodeNormal node_normal;
        Mesh_Deformer& mesh_deformer;
        Checkpoint& chkp;
        std::map<dolfin::uint, std::vector<dolfin::uint> > send_ghost;
        std::vector<Function*> testmesh;
        std::vector<Function *>func;
        std::vector<Vector *> vec;
        std::vector<Vector*> testvec;

        double volume_pressure;
        double time_since_cycle_start;
        uint *indices, *c_indices;  
        uint fix_point; // id of apex
        uint fix_point_core; // id of PE owning the fix_point
        uint mitral_point;
        uint mitral_point_core;

        int root;
        uint  outflowindex;
        uint core_normal;
        uint normal_index;
        bool has_outflow;
        int numberofcores;
        int savecounter;
        int total_counter; 
        real cen[DIM];
        real old_volume;
        real total_Entry; 
        real* mass_flow_rate;
        real* phi_valve; 
        real* theta;
        MeshFunction<dolfin::uint> sub_domains_facets_ale;
        real area;
        real qual_min;
        int no_samples;
        bool check_restart;
        real total_outflow;
        real total_outflow_parallel;
        real Mean_parallel;
        real Max_parallel;
        real cfl; 
        real tolerance; 
    }; // class ALESolver
  } // namespace unicorn
} // namespace dolfin
#endif
