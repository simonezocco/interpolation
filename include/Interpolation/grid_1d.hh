#pragma once

#include "Interpolation/default.hh"
#include "Interpolation/chebyshev_grid.hh"
#include "Interpolation/generic_grid.hh"
#include "Interpolation/grid_maps.hh"
#include "Interpolation/grid_concepts.hh"
#include "Interpolation/gauss_kronrod.hh"
#include <cstdint>

namespace Interpolation
{
struct SingleDiscretizationInfo {
public:
   /// @name Default Constructors
   /// @{
   /// @cond
   SingleDiscretizationInfo()                                                     = default;
   SingleDiscretizationInfo(const SingleDiscretizationInfo &other)                = default;
   SingleDiscretizationInfo &operator=(const SingleDiscretizationInfo &other)     = default;
   SingleDiscretizationInfo(SingleDiscretizationInfo &&other) noexcept            = default; //noexcept per usare move e non copia, passo un riferimento ad un rvalue e faccio puntare al buffer (contenuto) del temporaneo
   SingleDiscretizationInfo &operator=(SingleDiscretizationInfo &&other) noexcept = default;
   /// @endcond
   ///@}

   /**
    * @brief Construct a new SingleDiscretizationInfo from the specified parameters
    *
    * @param inter           Intervals division points in the physical variable ex {0.0, 0.2, 1.0} 2 intervals
    * @param g_size          Polynomial degree in each interval ex. {16, 16} 2 intervals
    * @param to_i_space      Map from physical space to interpolation space (default: identity)
    * @param to_i_space_der  Derivative map from physical space to interpolation space (default:
    * 'one' fnc)
    * @param to_p_space      Map from interpolation space to physical space (default: identity)
    * @param to_p_space_der  Derivative map from interpolation space to physical space (default:
    * 'one' fnc)
    */
   SingleDiscretizationInfo(std::vector<double> inter, std::vector<size_t> g_size,
                            std::function<double(double)> to_i_space = details::identity_maps::tis,
                            std::function<double(double)> to_i_space_der
                            = details::identity_maps::tis_d,
                            std::function<double(double)> to_p_space = details::identity_maps::tps,
                            std::function<double(double)> to_p_space_der
                            = details::identity_maps::tps_d);

   /// Intervals in interpolation space
   std::vector<std::pair<double, double>> intervals;
   /// Intervals in physical space
   std::vector<std::pair<double, double>> intervals_phys;
   /// Polynomial degree for each interval
   std::vector<size_t> grid_sizes;

   /// Map to interpolation space
   std::function<double(double)> to_inter_space;
   /// Derivative of map to interpolation space
   std::function<double(double)> to_inter_space_der;
   /// Map to physical space
   std::function<double(double)> to_phys_space;
   /// Derivative of map to physical space
   std::function<double(double)> to_phys_space_der;
};

/**
 * TEMPLATE function, there's no need for static or inline
 * @brief Builds a SingleDiscretizationInfo from a map type
 *
 * @tparam PIM struct with the static functions tis, tis_d, tps, tps_d (see grid_maps.hh & grid_concepts.hh)
 * @param inter Intervals division points in the physical variable ex {0.0, 0.2, 1.0} 2 intervals
 * @param g_size Grid size of each subinterval (dimension = inter.size() - 1)
 *
 * Ex: auto info = make_discretization_info<details::log_0_maps>({0.1, 0.5, 2.}, {16, 16})
 */
template <class PIM>
requires cpt::isPIM<PIM>
SingleDiscretizationInfo make_discretization_info(std::vector<double> inter,
                                                  std::vector<size_t> g_size)
{
   return SingleDiscretizationInfo(inter, g_size, PIM::tis, PIM::tis_d, PIM::tps, PIM::tps_d);
}


//-------------------------------------------------------------------------------------------------------
//                         GRID 1D
//-------------------------------------------------------------------------------------------------------

/**
 * @brief Grid1D struct
 *
 * Containes all the grid points and weights that characterize a grid
 */
struct Grid1D {
   /// @name Default Constructors
   /// @{
   /// Compiler supplied constructors
   /// @cond
   Grid1D()                                   = default;
   Grid1D(const Grid1D &other)                = default;
   Grid1D &operator=(const Grid1D &other)     = default;
   Grid1D(Grid1D &&other) noexcept            = default;
   Grid1D &operator=(Grid1D &&other) noexcept = default;
   /// @endcond
   /// @}

   /**
    * @brief Construct a new Grid1D object
    *
    * @param d_info The Discretization info structure, holds the intervals, the polynomial
    * degrees and the physical <-> interpolation space maps
    */
   Grid1D(const SingleDiscretizationInfo &d_info);

   /**
    * @brief Get the der matrix entry D_{a,j; b,k}
    *
    * @param a left sub-interval index
    * @param j index in the a-th sub-interval
    * @param b right sub-interval index
    * @param k index in the b-th sub-interval
    * @return double D_{a,j; b,k} (= 0 if a!=b)
    */
   double get_der_matrix(size_t a, size_t j, size_t b, size_t k) const;

   /**
    * @brief Get the support of the `index`-th weight in interpolation space
    *
    * @param index The index of the weight
    * @return std::pair<double, double> The support of the weight (u_low, u_high)
    */
   std::pair<double, double> get_support_weight_aj(size_t index) const
   {
      return _d_info.intervals[_from_idx_to_inter[index]];
   }

   /**
    * @brief Get the support of the `index`-th weight in physical space
    *
    * @param index The index of the weight
    * @return std::pair<double, double> The support of the weight (x_low, x_high)
    */
   std::pair<double, double> get_phys_support_weight_aj(size_t index) const
   {
      return _d_info.intervals_phys[_from_idx_to_inter[index]];
   }

   /**
    * @brief Get Reference to standard grid for the given weight index
    *        return by const reference to g._stored_grids.at(_d_info.grid_sizes[_from_idx_to_inter[j]])
    */
   const Chebyshev::StandardGrid &get_std_grid(size_t j) const
   {
      return _stored_grids.at(_d_info.grid_sizes[_from_idx_to_inter[j]]);
   }

   /**
    * @brief Get Reference to vector_d of the given integral weights
    *        return by const reference to g._integral_weights
    */

   const vector_d& get_integral_weights() const
   { 
      return _integral_weights;
   }

   /**
    * @brief Interpolate on the grid
    *
    * @tparam ReturnType The type of the output variable: double, std::complex<double>
    * @tparam InnerType The type of the inner variable (indexable container, with elements of
    * type ReturnType)
    * @param y the point in which the interpolation is requested
    * @param input The input discretization container, contains the discretized values on the
    * grid. For a function of 2 variables ex. a vector of functions in z discretized in x
    * std::vector<std::function<double(double)>> g(grid.c_size);
    * g[j] = [xj](double z) { return f(xj, z); };       // value at node j = a function of z
    * @param make_zero Create a `zero` object of type ReturnType
    * The template doesn't know how to initialize it to zero
      []()    { return 0.; }                                // double
      []()    { return std::complex<double>(0., 0.); }      // complex
      []()    { return std::valarray<double>(0., 3); }      // vector of length 3
    * @param args arguments to be passed to the input es function of 2 variables f(x,z) discretized in x
    * @return The interpolated value
    *
    * @warning ReturnType and InnerType must satisfy the `cpt::InterpolateCompatible<ReturnType,
    * InnerType>` concept, which ensures that the InnerType can be properly indexed, multiplied
    * by scalar values, and its element can be summed to a ReturnType variable
    */
   template <class ReturnType, class InnerType, class... Args>
   requires cpt::InterpolateCompatible<ReturnType, InnerType, Args...>
   ReturnType interpolate(double x, const InnerType &input,
                          const std::function<ReturnType()> &make_zero, Args &&...args) const
   {
      const double u = _d_info.to_inter_space(x);
      
      ReturnType res = make_zero();

      for (size_t j = 0; j < size; j++) {
         auto supp = get_support_weight_aj(j);
         if (u < supp.first || u > supp.second) continue;
         if constexpr (cpt::InterpolateCompatibleIndex<ReturnType, InnerType>) {
            res += input[_from_iw_to_ic[j]] * _weights[j](u, get_std_grid(j));
         } else if constexpr (cpt::InterpolateCompatibleEvaluate<ReturnType, InnerType, Args...>) {
            res += input[_from_iw_to_ic[j]].Evaluate(std::forward<Args>(args)...)
                 * _weights[j](u, get_std_grid(j));
         } else if constexpr (cpt::InterpolateCompatibleFunctor<ReturnType, InnerType, Args...>) {
            res += input[_from_iw_to_ic[j]](std::forward<Args>(args)...)
                 * _weights[j](u, get_std_grid(j));
         } else {
            throw std::invalid_argument("Cannot interpolate");
         }
      }
      return res;
   }

   /**
    * @brief Interpolate the derivative on the grid
    *
    * @tparam ReturnType The type of the output variable
    * @tparam InnerType The type of the inner variable (indexable container, with elements of
    * type ReturnType)
    * @param y The point in which the interpolation is requested
    * @param jac_ext The external jacobian, for any additional variable transformation
    * @param input The input discretization container, contains the discretized values on the
    * grid
    * @param make_zero Create a `zero` object of type ReturnType
    * @return The derivative of the interpolated value
    *
    * @warning ReturnType and InnerType must satisfy the `cpt::InterpolateCompatible<ReturnType,
    * InnerType>` concept, which ensures that the InnerType can be properly indexed, multiplied
    * by scalar values, and its element can be summed to a ReturnType variable
    */
   template <class ReturnType, class InnerType, class... Args>
   requires cpt::InterpolateCompatible<ReturnType, InnerType, Args...>
   ReturnType interpolate_der(double y, const InnerType &input,
                              const std::function<ReturnType()> &make_zero, Args &&...args) const
   {
      const double u   = _d_info.to_inter_space(y);
      const double jac = _d_info.to_inter_space_der(y);
      ReturnType res   = make_zero();
      for (size_t j = 0; j < size; j++) {
         auto supp = get_support_weight_aj(j);
         if (u < supp.first || u > supp.second) continue;
         if constexpr (cpt::InterpolateCompatibleIndex<ReturnType, InnerType>) {
            res += input[_from_iw_to_ic[j]] * jac * _weights_der[j](u, get_std_grid(j));
         } else if constexpr (cpt::InterpolateCompatibleEvaluate<ReturnType, InnerType, Args...>) {
            res += input[_from_iw_to_ic[j]].Evaluate(std::forward<Args>(args)...) * jac
                 * _weights_der[j](u, get_std_grid(j));
         } else if constexpr (cpt::InterpolateCompatibleFunctor<ReturnType, InnerType, Args...>) {
            res += input[_from_iw_to_ic[j]](std::forward<Args>(args)...) * jac
                 * _weights_der[j](u, get_std_grid(j));
         } else {
            throw std::invalid_argument("Cannot interpolate");
         }
      }
      return res;
   }

   /**
    * @brief Get the double weights object Gij = int(W_iW_j)
    * for int(fg) = sum_ij fi Gij gj
    * using GK to calculate the integral with default tolls
    * @param make_zero_matrix function that creates a zero initialized matrix of the chosen type
    * @param toll_rel relative tolerance for GK<41> on the subintervals
    * @param toll_abs absolute tolerance for GK<41> on the subintervals
    * @return M for example Eigen::MatrixXd or matrix_d defined in Include/default.hh
    */
   template <class M>
   requires cpt::Index2DMat<M> || cpt::Index2DVecVec<M>
   M get_double_weights(const std::function<M(size_t, size_t)>& make_zero_matrix, 
                              double toll_rel = 1.0e-10, double toll_abs = 1.0e-13 ) const
   {

      M G = make_zero_matrix(c_size, c_size);

      auto add = [&G](size_t c, size_t d, double v) {
         if constexpr (cpt::Index2DMat<M>){
            G(c, d) += v;
         }
         else if constexpr (cpt::Index2DVecVec<M>){
            G[c][d] += v;
         }
      };
      //for each subinterval
      for( size_t a = 0; a < _d_info.intervals.size(); a++){
               
         //estremi in u
         const double first = _d_info.intervals[a].first;
         const double second = _d_info.intervals[a].second;
         const auto& grid      = _stored_grids.at(_d_info.grid_sizes[a]);

         for (size_t i = _delim_indexes[a]; i < _delim_indexes[a+1]; i++){
            for(size_t j = _delim_indexes[a]; j <= i; j++){
               
               //integranda in u int dx = int x'(u) du
               auto f = [this, i, j, &grid](double u){
                  return _weights[i](u, grid) * _weights[j](u, grid) * _d_info.to_phys_space_der(u);
               };

               double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

               size_t c = _from_iw_to_ic[i];
               size_t d = _from_iw_to_ic[j];

               // G symmetric
               add(c, d, integral);
               if(c != d) add(d, c, integral);
            }
         }
      }
      
      return G;
   }

   /**
    * @brief Computes the discretized integral on the grid
    *
    * @param make_zero_matrix function that creates a zero initialized matrix of the chosen type
    * @param kernel The kernel function K(x, y)
    * @param weight_Q Eventual weight Q function of (y)
    * @param toll_rel relative tolerance for GK<41> on each subintervals
    * @param toll_abs absolute tolerance for GK<41> on each subintervals
    * @return Mat The discretized representation of the integral
    *
    * PROBLEM: solve g(x) = int dy K(x, y) Q(y) f(y)
    *          M_ic = int dy K(x_i, y) Q(y) W_c(y)
    *          g(x_i) ~ sum_c M_ic f(x_c)
    * 
    *  Output on the nodes (same form as the input): g(x_i)
    *  Error: interpolation of f(y) ~ p(y) = sum_c f_c W_c(y) + quadrature error GK for the integral
    * 
    *  g(x) at any x by interpolation of g_i
    *  Error: same + interpolation error for g(x) ~ q(x) = sum_c g_c W_c(x)
    * 
    */
   template <class Mat>
   requires cpt::Index2DMat<Mat> || cpt::Index2DVecVec<Mat>
   Mat integrate_kernel(const std::function<Mat(size_t, size_t)>& make_zero_matrix, const std::function<double(double, double)> &kernel,
               const std::function<double(double)> &weight_Q = [](double) {return 1.;},
               double toll_rel = 1e-10, double toll_abs = 1e-13) const
   {
      Mat M = make_zero_matrix(c_size, c_size);

      auto add = [&M](size_t i, size_t c, double v) {
         if constexpr (cpt::Index2DMat<Mat>){
            M(i, c) += v;
         }
         else if constexpr (cpt::Index2DVecVec<Mat>){
            M[i][c] += v;
         } else {
            throw std::invalid_argument("Matrix container doesn't support neither M(i,c) += v nor M[i][c] += v");
         }
      };

      for( size_t i = 0; i < c_size; i++){

         const double x_i = _coord[i];

         for(size_t a = 0; a < _d_info.intervals.size(); a++){

            //estremi in u
            const double first  = _d_info.intervals[a].first;
            const double second = _d_info.intervals[a].second;
            const auto&  grid   = _stored_grids.at(_d_info.grid_sizes[a]);
            
            //weight indexes for the subinterval a
            for (size_t iw = _delim_indexes[a]; iw < _delim_indexes[a+1]; iw++){


               auto f = [&](double u){
                  const double y = _d_info.to_phys_space(u);
                  return kernel(x_i, y) * weight_Q(y) * _weights[iw](u, grid) * _d_info.to_phys_space_der(u);
               };

               double integral = GaussKronrod<GK_41>::integrate(f, first, second, toll_rel, toll_abs);

               size_t c = _from_iw_to_ic[iw];

               add(i, c, integral);
            }
         }
      }
      return M;
   }

   /**
    * @brief Computes the integral operator directly at any point x (no matrix)
    *
    * @param x The point where g is evaluated
    * @param kernel The kernel K(x, y)
    * @param fj The values of f on the nodes (e.g. from Discretize)
    * @param weight_Q Eventual weight Q(y)
    * @param toll_rel relative tolerance for GK<41> on each subintervals
    * @param toll_abs absolute tolerance for GK<41> on each subintervals
    * @return double g(x)
    *
    * PROBLEM: solve g(x) = int dy K(x, y) Q(y) f(y)   at a given x
    *          g(x) ~ int dy K(x, y) Q(y) p(y),   p(y) = sum_c f_c W_c(y)
    *
    *  Output: a single value g(x), one GK integral per call
    *  Error: interpolation of f(y) ~ p(y) + quadrature error GK for the integral
    *         (no interpolation of g, better if K(x,y) not smooth in x)
    * ((the grid x_i built to resolve f(y) in y, but maybe not fit to resolve K(x,y) in x))
    *
    *  For x = x_i coincides with g(x_i) = sum_c M_ic f_c, and M_ic with integrate_kernel
    */
   double integrate_kernel_at_x(double x, const std::function<double(double, double)> &kernel,
                   const std::vector<double> &fj,
                   const std::function<double(double)> &weight_Q = [](double) { return 1.; },
                   double toll_rel = 1e-10, double toll_abs = 1e-13) const;

   /**
    * @brief Computes the integral weights of the grid for a kernel K(y)
    *
    * @param kernel The kernel K(y)
    * @param toll_rel relative tolerance for GK<41> on each subinterval
    * @param toll_abs absolute tolerance for GK<41> on each subinterval
    * @return vector_d V_c, of size c_size
    *
    * PROBLEM: compute I = int dy K(y) f(y)
    *          V_c = int dy K(y) W_c(y)
    *          I ~ sum_c V_c f_c
    *
    *  Output: one weight per node
    *  Error: interpolation of f(y) ~ p(y) = sum_c f_c W_c(y) + quadrature error GK for the integral
    *
    */
   vector_d integrate(const std::function<double(double)> &kernel, double toll_rel = 1e-10, double toll_abs = 1e-13) const;

/**
    * @brief Integral weights with subtraction at node k (kernels with simple pole)
    *
    * @param kernel The kernel K(y), singular for y -> x_k
    * @param k Index of the node where K is singular (default 0: lower bound), k must be the index of a subinterval edge!
    * STRATEGY: put the singularity x_k at the edge of a subinterval a
    * after subinterval a: k = n_0 + ... + n_a (n_b = grid_sizes[b], polynomial degrees)
    * k = 0, ..., coord.size() - 1
    * @param toll_rel relative tolerance for GK<41> on each subinterval
    * @param toll_abs absolute tolerance for GK<41> on each subinterval
    * @return vector_d V, of size c_size, with V[c] = int dy K(y) W_c(y)       for c != k
    *                                          V[k] = int dy K(y) (W_k(y) - 1) for c  = k
    * 
    * In the main() add C = int dy K(y), computed analytically to V[k] += C
    * and int dy K(y) f(y) ~ sum_c V[c] f[x_c]
    *
    * see [1] below
    */
   vector_d integrate_subtr(const std::function<double(double)> &kernel, size_t k = 0,
                            double toll_rel = 1e-10, double toll_abs = 1e-13) const;

   /// Discretization infos
   SingleDiscretizationInfo _d_info;
   ///  Stored StandardGrid(p) on [-1,1], built once and shared by all subintervals of degree p.
   /// Members: _p = p, _tj = nodes cos(j*pi/p) (p+1), _betaj, poly_weight =l_j , _Dij = l_j'(t_k)...
   std::map<size_t, Chebyshev::StandardGrid> _stored_grids;
   /// The intepolating weights //tutti i pesi di tutti i sottointervalli (in u l_j(t(u))
   std::vector<std::function<double(double, const Chebyshev::StandardGrid &)>> _weights;
   /// Derivative of the interpolating weights functions of u (dw / du) w(u) = l(t(u)) df/dx = sum_j f_j * (dw_j/du) * (du/dx) {du/dx da mettere in interpolate}.
   std::vector<std::function<double(double, const Chebyshev::StandardGrid &)>> _weights_der;
   /// Weights minus 1 (w-1) //serve per integrare singolarità int( K(y)w(y) con K singolare in un estremo)
   std::vector<std::function<double(double, const Chebyshev::StandardGrid &)>> _weights_sub;
   /// Grid1D nodes in physical space
   std::vector<double> _coord;
   /// Grid1D nodes in interpolation space
   std::vector<double> _coord_inter;

   /* Conversion map from index in the weight array to index in the node array (i pesi di confine hanno un nodo condiviso)
   iw:  0 1 2 3 4 | 5 6 7 8 9 | 10 11 12 ... 18 peso l_i
   ic:  0 1 2 3 4 | 4 5 6 7 8 |  8  9 10 ... 16 nodo x_i
   */
   std::vector<i32> _from_iw_to_ic;

   /* Conversion map from index in the node array to indexes in the weight array
   ic:  0    1    2    3    4       5    ...  8        9   ...  16   nodo
   iw: {0}  {1}  {2}  {3}  {4,5}   {6}  ... {9,10}   {11} ... {18}   pesi (due per i nodi di confine)
   */
   std::vector<std::vector<i32>> _from_ic_to_iw;

   /* Conversion map from index in the weight array to sub-interval index (idx -> a)
   iw:  0 1 2 3 4 | 5 6 7 8 9 | 10 ... 18 pesi
   a:   0 0 0 0 0 | 1 1 1 1 1 |  2 ...  2 sottointervalli
   */
   std::vector<size_t> _from_idx_to_inter;

   /// Weight derivative matrix MATRICE A BLOCCHI, uno per sottointervallo
   ///derivata di f sui nodi. Per il nodo k del sottointervallo a = [u_a, u_{a+1}]:
   ///
   ///   df/dx(x_k) = du/dx(x_k) * dt/du * sum_{j nel blocco a} f_{x(a,j)} * l_j'(t_k)
   ///              = tis_d(x_k) * (-2/(u_{a+1}-u_a)) * sum_j _der_matrix[j][k] * f[_from_iw_to_ic[j]]
   std::vector<std::vector<double>> _der_matrix;

   /// Vector of indexes in the weight array corresponding to intervals boundaries (dim = num
   /// intervals + 1)
   ///_delim_indexes = {0, 5, 10, 19} dove comincia il prossimo sottointervallo +  valore finale indice di peso
   ///iw:   0 1 2 3 4 | 5 6 7 8 9 | 10 11 ... 18
   std::vector<size_t> _delim_indexes;

   /// Vector of integrals of the weights
   vector_d _integral_weights;

   /// Number of weights
   size_t size = 0;
   /// Number of weights (as signed integer)
   i32 size_li = 0;
   /// Number of nodes
   size_t c_size = 0;
   /// Number of nodes (as signed integer)
   i32 c_size_li = 0;
};


/*
make_zero_container is a function that given the size, creates a container of that size ex:

auto fj = Discretize<std::vector<double>, double>(grid, foo, [](size_t n) { return std::vector<double>(n, 0.); });

auto zeri = [](size_t n) { return std::vector<double>(n, 0.); };

std::vector<double> zero_container(size_t n) { return std::vector<double>(n, 0.); }

*/
template <typename O, typename T>   // T ReturnType O Container in[i]
requires cpt::InterpolateCompatible<T, O>
O Discretize(const Grid1D &grid, const std::function<T(double)> &fnc,
             const std::function<O(size_t)> &make_zero_container)
{
   O res = make_zero_container(grid.c_size);
   for (size_t i = 0; i < grid.c_size; i++) {
      res[i] = fnc(grid._coord[i]);
   }
   return res;
}

} // namespace Interpolation

   /* [1]

    * PROBLEM: compute I = int dy K(y) f(y) with K singular at y = x_k
    * STRATEGY:  I = int dy K(y) [f(y) - f(x_k)]  +  f(x_k) * C,     C = int dy K(y)
    *            so that f(y) - f(x_k) ~ (y - x_k) cancels the pole of K
    * 
    *            f(y) - f(x_k) ~ sum_c f_c [W_c(y) - delta_ck]
    * delta_ck instead of W_c(x_k) in the code as with the half open convention of the weight,
    * W_c(x_k) = w_left (x_k) + w_right(x_k) but w_left(x_k) = 0 so it doesn't cancel the pole
    * in the integration on the left subinterval
    * 
    *            V[c] = int dy K(y) W_c(y)         for c != k
    *            V[k] = int dy K(y) (W_k(y) - 1)   for c  = k
    *
    * In the main() add C analytically computed
    *            V[k] += C;
    *            int dy K(y) f(y) ~ sum_c V[c] f_c
    * 
   */