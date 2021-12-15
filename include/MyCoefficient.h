#ifndef H_MY_COEFFICIENT_H
#define H_MY_COEFFICIENT_H

#include <dolfin/fem/Coefficient.h>

using namespace dolfin;

class MyCoefficient : public Coefficient {
  public:

  /// Evaluate function at given point in cell
  void evaluate( real *            values,
                 const real *      coordinates,
                 const ufc::cell & cell ) const;

  //--- INTERFACE -------------------------------------------------------------

  /// Evaluate function at given points in cell
  void evaluate( size_t            n,
                         real *            values,
                         const real *      coordinates,
                         const ufc::cell & cell ) const;

  /// Evaluate function at given point
  void eval( real * values, const real * x ) const;

  /// Return the rank of the value space
  auto rank() const -> size_t ;

  /// Return the dimension of the value space for axis i
  auto dim( size_t i ) const -> size_t;

  // Return the value size
  auto value_size() const -> size_t;

  /// Interpolate function to finite element space on cell
  void interpolate( real *                      coefficients,
                            UFCCell const &             cell,
                            ufc::finite_element const & finite_element ) const;

  /// Interpolate function to finite element space on facet
  void interpolate( real *                      coefficients,
                            UFCCell const &             cell,
                            ufc::finite_element const & finite_element,
                            size_t                      facet ) const;

  /// Synchronize values
  void sync();

  void sync(Time const & t);

  /// Display basic information
  void disp() const;

};

#endif