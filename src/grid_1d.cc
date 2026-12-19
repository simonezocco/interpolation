#include <Interpolation/grid_1d.hh>
#include <algorithm> // std::find

namespace Interpolation
{


//namespace anonimo privato per questo file -> no problemi nel linking di più .cc
namespace
{
// Each subinterval u in [u_a, u_(a+1)] has to be mapped to t in [-1,1] to use the interpolation polynomials
// u=a <=> t=+1 perchè i nodi di Cheb-Lob sono decrescenti in j e partono da 1, così vengono crescenti in u (j=0 t = 1 u = a)
// u=b <=> t=-1

/// t(u) da u in [a,b] a t in [-1,1]
double from_ab_to_m1p1(double u, double a, double b) noexcept
{
   return -2 * (u - a) / (b - a) + 1;
};

/// u(t) da t in [-1,1] a u in [a,b]
double from_m1p1_to_ab(double t, double a, double b) noexcept
{
   return (b - a) * (1 - t) * 0.5 + a;
};

/// dt/du
double from_ab_to_m1p1_der(double a, double b) noexcept
{
   return -2 / (b - a);
};

} // namespace

SingleDiscretizationInfo::SingleDiscretizationInfo(std::vector<double> inter,
                                                   std::vector<size_t> g_size,
                                                   std::function<double(double)> to_i_space,
                                                   std::function<double(double)> to_i_space_der,
                                                   std::function<double(double)> to_p_space,
                                                   std::function<double(double)> to_p_space_der)
    : intervals(inter.size() - 1, {0, 0}), intervals_phys(inter.size() - 1, {0, 0}),
      grid_sizes(g_size), to_inter_space(to_i_space), to_inter_space_der(to_i_space_der),
      to_phys_space(to_p_space), to_phys_space_der(to_p_space_der)
{
   if (g_size.size() != (inter.size() - 1)) {
      throw std::runtime_error("[SingleDiscretizationInfo] Incompatible sizes for number of "
                               "subintervals ("
                               + std::to_string(inter.size() - 1)
                               + ") and entries in the "
                                 "vector of number of points for each subinterval ("
                               + std::to_string(g_size.size()) + ")");
   }
   for (size_t i = 0; i < inter.size() - 1; i++) {
      intervals[i]      = {to_i_space(inter[i]), to_i_space(inter[i + 1])};
      intervals_phys[i] = {inter[i], inter[i + 1]};
   }

   // Check on order of intervals in x and in u
   for (size_t i = 0; i < intervals.size(); i++) {
   if (!(intervals_phys[i].first < intervals_phys[i].second))
      throw std::invalid_argument("[SingleDiscretizationInfo] x_i in inter must be strictly increasing (interval "
                                  + std::to_string(i) + ")");
   if (!(intervals[i].first < intervals[i].second))
      throw std::invalid_argument("[SingleDiscretizationInfo] u_i and so the function to_i_space must be increasing (interval "
                                  + std::to_string(i) + ")");
}

};


Grid1D::Grid1D(const SingleDiscretizationInfo &d_info) : _d_info(d_info)
{
   size = 0;
   if (d_info.intervals.size() == 0) {
      size_li   = 0;
      c_size    = 0; // otherwise c_size = size - d_info.intervals.size() + 1; below would give a phantom node
      c_size_li = 0;
      return;
   }

   for (size_t i = 0; i < d_info.intervals.size(); i++) {
      // NOTE: This works ok because grid_sizes stores p degree of polynomial, but the points are p+1 always
      // NOTE: This is implementation of non-overlapping grids, leading to simpler weights
      // TODO: Interpolation was good in tests, but I need to check that the Kernels are not screwed
      // For subtraction integral Kernels see [1] below

      size += d_info.grid_sizes[i] + 1;

      // in map .find gives a pointer if the element with that key is found, otherwise gives a special pointer .end() = NOT FOUND
      // OR if (!_stored_grids.contains(d_info.grid_sizes[i]))
      if (_stored_grids.find(d_info.grid_sizes[i]) == _stored_grids.end()) {
         _stored_grids.emplace(d_info.grid_sizes[i], Chebyshev::StandardGrid(d_info.grid_sizes[i]));
      }
   }

   size_li   = static_cast<index_t>(size);   //size in signed integer
   c_size    = size - d_info.intervals.size() + 1; // nodes = weights - intervals + 1 (I have 2 weight per ending node of a subinterval)
   c_size_li = static_cast<index_t>(c_size);

   _weights.resize(size);
   _weights_der.resize(size);
   _weights_sub.resize(size);
   _from_iw_to_ic.resize(size);
   _from_idx_to_inter.resize(size);

   _coord.resize(c_size);
   _coord_inter.resize(c_size);
   _delim_indexes.resize(d_info.intervals.size() + 1); // idx where first subinterval starts + beginning 0 {0, 5, 10, 19}

   _der_matrix.resize(size);
   for (size_t i = 0; i < size; i++)
      _der_matrix[i].resize(size);

   // No check on order of the interval
   // **Added on SingleDiscretizationInfo
   //index_t signed integer
   index_t index       = 0;
   index_t index_coord = 0;
   for (size_t a = 0; a < d_info.intervals.size(); a++) {

      const Chebyshev::StandardGrid &sg = _stored_grids.at(d_info.grid_sizes[a]);
      _delim_indexes[a]                 = index;

      for (size_t j = 0; j <= d_info.grid_sizes[a]; j++) {
         // NOTE: _coord stores only the UNIQUES coordinates
         // (not the right endpoint of a subinterval or we are in the last subinterval)
         if (j != d_info.grid_sizes[a] || (a == d_info.intervals.size() - 1)) {
            _coord_inter[index_coord]
                = from_m1p1_to_ab(sg.t(j), d_info.intervals[a].first, d_info.intervals[a].second);

            _coord[index_coord] = d_info.to_phys_space(_coord_inter[index_coord]);
         }

         _from_iw_to_ic[index]     = index_coord;
         _from_idx_to_inter[index] = a;
         if (j != d_info.grid_sizes[a]) index_coord++; //increases only if not the right endpoint of subinter. [a,b] [b,c]...

         // Note: in order to have proper assignement operator
         // I cannot use [this] in the lambdas. Hence, I need to
         // pass the needed variables by value to the lambdas.
         // SEE [2] below
         size_t cached_int_size                 = _d_info.intervals.size();
         std::pair<double, double> cached_inter = _d_info.intervals[a];

         // ------------------------------
         //   condition_x for the half open convention
         //   not last subinterval:  first <= u <  second   -> [first, second)
         //   last subinterval:      first <= u <= second   -> [first, second]
         _weights[index] = [a, j, cached_int_size,
                            cached_inter](double u, const Chebyshev::StandardGrid &sg) -> double {
            double res = 0;

            bool condition_x
                = a == cached_int_size - 1 ? u <= cached_inter.second : u < cached_inter.second;
            if (u >= cached_inter.first && condition_x) {
               res += sg.poli_weight(from_ab_to_m1p1(u, cached_inter.first, cached_inter.second),
                                     j);
            }

            return res;
         };

         // ------------------------------
         //wj(u) = lj(t(u))
         // dwj/du = (dlj/dt) * (dt/du); du/dx is applied later in interpolate_der
         // df/dx = sum_j fj * [ (dlj/dt) * (dt/du) ] * (du/dx)

         _weights_der[index] = [a, j, cached_int_size, cached_inter](
                                   double u, const Chebyshev::StandardGrid &sg) -> double {
            double res = 0;

            bool condition_x
                = a == cached_int_size - 1 ? u <= cached_inter.second : u < cached_inter.second;
            if (u >= cached_inter.first && condition_x) {
               const double dt_du = from_ab_to_m1p1_der(cached_inter.first, cached_inter.second);
               const double dlj_dt = sg.poli_weight_der(
                   from_ab_to_m1p1(u, cached_inter.first, cached_inter.second), j);
               res += dlj_dt * dt_du;
            }

            return res;
         };
         // For subtraction prescriptions w(u) - 1
         _weights_sub[index] = [a, j, cached_int_size, cached_inter](
                                   double u, const Chebyshev::StandardGrid &sg) -> double {
            double res = 0;

            bool condition_x
                = a == cached_int_size - 1 ? u <= cached_inter.second : u < cached_inter.second;
            if (u >= cached_inter.first && condition_x) {
               res += sg.poli_weight(from_ab_to_m1p1(u, cached_inter.first, cached_inter.second), j)
                    - 1;
            }

            return res;
         };

         ///   _der_matrix[(a,j)][(b,k)] = l_j'(t_k) for a = b same subinterval
         index_t inner_index = 0;
         for (size_t b = 0; b < d_info.intervals.size(); b++) {
            for (size_t k = 0; k <= d_info.grid_sizes[b]; k++) {
               _der_matrix[index][inner_index++] = get_der_matrix(a, j, b, k);
            }
         }
         index++;
      }
   }
   // I add last index of last subinterval + 1
   _delim_indexes[d_info.intervals.size()] = index;

   _from_ic_to_iw.resize(c_size);
   for (size_t i = 0; i < _from_iw_to_ic.size(); i++) {
      _from_ic_to_iw[_from_iw_to_ic[i]].push_back(i);
   }

   _integral_weights = integrate([](double) { return 1.; });

}


double Grid1D::get_der_matrix(size_t a, size_t j, size_t b, size_t k) const
{
   if (a != b) return 0.0;
   return _stored_grids.at(_d_info.grid_sizes[a])._Dij[j][k];
}

double Grid1D::integrate_kernel_at_x(double x, const std::function<double(double, double)> &kernel,
                   const std::vector<double> &fj,
                   const std::function<double(double)> &weight_Q,
                   double toll_rel, double toll_abs) const
{
   
   if (fj.size() != c_size)
   throw std::invalid_argument("integrate_kernel_at_x: fj has size " + std::to_string(fj.size())
                               + ", expected " + std::to_string(c_size));
   if (!std::isfinite(x))
   throw std::invalid_argument("integrate_kernel_at_x: x is NaN or inf");

   double res = 0;

   auto f = [&](double u){

      const double y = _d_info.to_phys_space(u);
      const double p = interpolate<double>(y, fj, [](){return 0.;});

      return kernel(x, y) * weight_Q(y) * p * _d_info.to_phys_space_der(u);
   };


   for(size_t a = 0; a < _d_info.intervals.size(); a++){

      //estremi in u
      const double first  = _d_info.intervals[a].first;
      const double second = _d_info.intervals[a].second;

      double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

      res += integral;
   };

   return res;
}



vector_d Grid1D::integrate(const std::function<double(double)> &kernel, double toll_rel, double toll_abs) const
{
   vector_d V(c_size, 0.);

   for(size_t a = 0; a < _d_info.intervals.size(); a++){

      //estremi in u
      const double first  = _d_info.intervals[a].first;
      const double second = _d_info.intervals[a].second;
      const auto&  grid   = _stored_grids.at(_d_info.grid_sizes[a]);

      for (size_t iw = _delim_indexes[a]; iw < _delim_indexes[a+1]; iw++){

         auto f = [&](double u){

            const double y = _d_info.to_phys_space(u);

            return kernel(y) * _weights[iw](u, grid) * _d_info.to_phys_space_der(u);
         };

         double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

         V[_from_iw_to_ic[iw]] += integral;

      }

   }

   return V;

}


   vector_d Grid1D::integrate_subtr(const std::function<double(double)> &kernel, size_t k,
                            double toll_rel, double toll_abs) const
   {
   
   if ( k > c_size - 1){
      throw std::invalid_argument("integrate_subtr: k = " + std::to_string(k)
                                 + ", outside the grid nodes range from 0 to " + std::to_string(c_size - 1));
   }

   // Indexes of the coordinates of the subintervals edges of the grid 
   // coord of subinterval a = n_0 + ... + n_a, with n_i grid sizes (polynomial degree per subinterval)
   std::vector<size_t> idx_c(_d_info.grid_sizes.size() + 1, 0);

   for ( size_t i = 0; i < _d_info.grid_sizes.size(); i++ ){
      
      idx_c[i + 1] = idx_c[i] + _d_info.grid_sizes[i];

   }
   // if k is not an element of the vector idx_c throw
   //std::find(iterator, iterator, element) gives an iterator to that element or the standard iterator .end() if not found

    if ( std::find(idx_c.begin(), idx_c.end(), k) == idx_c.end() ){
      throw std::invalid_argument("integrate_subtr: k = " + std::to_string(k)
                                 + ", expected to be exactly one of the subinterval edges");
   }
   
   vector_d V(c_size, 0.);

   for(size_t a = 0; a < _d_info.intervals.size(); a++){

      //edges in u
      const double first  = _d_info.intervals[a].first;
      const double second = _d_info.intervals[a].second;
      const auto&  grid   = _stored_grids.at(_d_info.grid_sizes[a]);

      for (size_t iw = _delim_indexes[a]; iw < _delim_indexes[a+1]; iw++){
         
         size_t c = _from_iw_to_ic[iw];

         if ( c != k ){

            auto f = [&](double u){
               const double y = _d_info.to_phys_space(u);
               return kernel(y) * _weights[iw](u, grid) * _d_info.to_phys_space_der(u);
            };

            double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

            V[c] += integral;

         }

      }


      //weight indexes of first and last weight of the subintervals
      const size_t iw_first = _delim_indexes[a];
      const size_t iw_second = _delim_indexes[a+1] - 1;
      //coordinate indexes of edges of the subinterval a
      const size_t ic_first = _from_iw_to_ic[iw_first];
      const size_t ic_second= _from_iw_to_ic[iw_second];

      // _weight_sub[iw] = _weight[iw] - 1 in the support of _weight[iw] and 0 elsewhere
      // I want it to be = - 1 outside the support of _weight[iw]
      //
      // k = ic_first      corresponds to right subinterval  [x_k , x_b]
      // k = ic_second     corresponds to left subinterval [x_a , x_k]
      
      if (k == ic_second){
         
         auto f = [&](double u){
            const double y = _d_info.to_phys_space(u);
            return kernel(y) * _weights_sub[iw_second](u, grid) * _d_info.to_phys_space_der(u);
         };

         double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

         V[k] += integral;

      }  else if (k == ic_first)  {

         auto f = [&](double u){
            const double y = _d_info.to_phys_space(u);
            return kernel(y) * _weights_sub[iw_first](u, grid) * _d_info.to_phys_space_der(u);
         };

         double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

         V[k] += integral;

      }  else  {

         auto f = [&](double u){
            const double y = _d_info.to_phys_space(u);
            return kernel(y) * (-1.) * _d_info.to_phys_space_der(u);
         };

         double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

         V[k] += integral;
      }
   }
   return V;
}

} // namespace Interpolation

      // [1]
      // Kernel: g(x) = int dy K(x,y) f(y)  -->  g(x_i) = sum_c M_ic f(x_c),  M_ic = int dy K(x_i,y) W_c(y)
      //
      // If K is singular for y -> x_i (typical, Kernels usually have diagonal part singular) one subtracts W_c(x_i):
      // [K with a SIMPLE POLE like 1/(y-x_i), W_i(y) - W_i(x_i) = (y - x_i) * W'_i(x_i) + o(y-x_i)]
      //
      //   M_ic = int K [W_c(y) - W_c(x_i)] + W_c(x_i) int K, with intK analytically computed
      //
      // !!!! W_c = at the node c, has 2 terms if ending node of a subinterval = w_n + w_0 
      // PROBLEM: { w_n supported in the left half subinterval} if x_i is an ending node of an internal subinterval,
      // w_n of the LEFT subinterval gives 0 in x_i (half open interval [a,x_i)) instead of 1 -> K pole not cancelled.
      //
      // SOLUTION: use W_c(x_i) = delta_ic (Lagrange polynomials), never W_c(x_i)
      // Inside the interval everything is fine (GK with gauss points doesn't evaluate at the start and end points).
      //
      // OVERVIEW: K(x_i, y) singular for y -> x_i
      // Subtraction:
      // g(x_i) = int dy K(x_i, y) [f(y) - f(x_i)]  +  f(x_i) int dy K(x_i, y)
      // 
      // (f(y) - f(x_i) ~ (y - x_i) * f'(x_i) cancels simple pole)
      // (int K: analytically)
      //
      //     f(y) - f(x_i) ~ sum_c f_c [W_c(y) - delta_ic] = p(y) - f_i:
      //     M_ic = int dy K(x_i, y) [W_c(y) - delta_ic]  +  delta_ic int dy K(x_i, y)
      //     g(x_i) ~ sum_c M_ic f_c

      // [2]
      // Lambdas stored in _weights must NOT capture [this]: the default copy/move of Grid1D copies that pointer unchanged,
      // pointing to the previous object Grid1D b = a; __this inside the lambda object being copied still points to &a.
      // so a copied/moved grid would use the original object's data.
      // [*this] is no fix as it would create a whole copy and nested lambdas. boom.
      // Hence: capture by value.
      //
      // Compiler turns a lambda into a struct that STORES the pointer [this]
      //
      //   struct __lambda {
      //      Grid1D* __this;                    // copy of 'this' taken when the lambda is created
      //      size_t  a, j;
      //      double operator()(double u, const StandardGrid& sg) const {
      //         auto inter = __this->_d_info.intervals[a];   // members read through the stored pointer
      //         ...
      //      }
      //   };
      //   _weights[index] = __lambda{ this, a, j };
      //
      // Copying/moving Grid1D copies _weights, hence __this for each lambda stored in weights[k] unchanged: the new grid's weights
      // still point to the original object (wrong data)