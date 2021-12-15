#include <dolfin.h>
#include "MyCoefficient.h"
  
  /// Evaluate function at given point in cell
  void MyCoefficient::evaluate( real *            values,
                 const real *      coordinates,
                 const ufc::cell & cell ) const{}

  //--- INTERFACE -------------------------------------------------------------

  /// Evaluate function at given points in cell
  void MyCoefficient::evaluate( size_t            n,
                         real *            values,
                         const real *      coordinates,
                         const ufc::cell & cell ) const{}

  /// Evaluate function at given point
  void MyCoefficient::eval( real * values, const real * x ) const {}

  /// Return the rank of the value space
  auto MyCoefficient::rank() const -> size_t {}

  /// Return the dimension of the value space for axis i
  auto MyCoefficient::dim( size_t i ) const -> size_t{}

  // Return the value size
  auto MyCoefficient::value_size() const -> size_t{}

  /// Interpolate function to finite element space on cell
  void MyCoefficient::interpolate( real *                      coefficients,
                            UFCCell const &             cell,
                            ufc::finite_element const & finite_element ) const{}

  /// Interpolate function to finite element space on facet
  void MyCoefficient::interpolate( real *                      coefficients,
                            UFCCell const &             cell,
                            ufc::finite_element const & finite_element,
                            size_t                      facet ) const {}

  /// Synchronize values
  void MyCoefficient::sync() {}

  void MyCoefficient::sync(Time const & t) {}

  /// Display basic information
  void MyCoefficient::disp() const {}