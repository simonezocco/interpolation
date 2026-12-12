#pragma once

#include <vector>
#include <utility>
#include <cstdint>
#include <functional>
#include <cmath>
#include <type_traits>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <map>

namespace Interpolation
{
using f64 = double;
using f32 = float;
using i32 = int32_t;
using u32 = uint32_t;

using vector_d = std::vector<double>;
struct matrix_d {
public:
   matrix_d(size_t n, size_t m, double c = 0.) : _data(n * m, c), _rows(n), _cols(m)
   {
   }

   double &operator()(size_t i, size_t j)
   {
      return _data[j + i * _cols];
   }
   //overload for const objects
   double  operator()(size_t i, size_t j) const { return _data[j + i * _cols]; }   // const method for read only objects

   matrix_d& operator+=(const matrix_d& m){
      if (_rows != m._rows || _cols != m._cols){
         throw std::invalid_argument("[matrix_d::operator+=] incompatible sizes");
      }

      for (size_t i = 0; i < _data.size(); i++){
          _data[i] += m._data[i];
         }
          return *this;
   }

   matrix_d &operator*=(double w){

      for (size_t k = 0; k < _data.size(); k++) _data[k] *= w;
   return *this;
   }

   //friend because it's a function not a member with private access. defines a + b
   //So I can use them for templates and concepts defined in Include/grid_concepts.hh
   friend matrix_d operator+(matrix_d a, const matrix_d &b) { a += b; return a; }
   friend matrix_d operator*(matrix_d a, double w) { a *= w; return a; }   // a*w
   friend matrix_d operator*(double w, matrix_d a) { a *= w; return a; }   // w*a


   size_t rows() const
   {
      return _rows;
   }
   size_t cols() const
   {
      return _cols;
   }

private:
   vector_d _data;
   size_t _rows, _cols;
};

} // namespace Interpolation
