
#pragma once

#include <concepts>
#include "Interpolation/default.hh"

namespace Interpolation
{

using index_t = i32; 
/*indexes with sign for operations with indexes (partial operation can be negative and size_t would result in a enormous number)
for Eigen library which uses std::int32_t and for reversed-for cycles 
( given n, for (Index i = n - 1; i >= 0; --i) works only with signed integer)
*/
namespace cpt
{

// =============================================================================
// ===================== DISCRETIZATION CONCEPTS ===============================
// =============================================================================
/**
 * @brief Checks if the given pair of ReturnType and InnerType can be used in the interpolation
 * routine
 *
 * @tparam ReturnType The output type
 * @tparam InnerType The input type, typically an indexable container of ReturnType
 *
 * @note Albeit rare, InnerType needs not to be a container of ReturnType objects,
 * it suffice that InnerType is indexable and (InnerType[i] * w) can be summed to
 * the ReturnTpe object
 * 
 * InnerType tipically a container double*, array, vector<double> for f(x_j) = f_j on the nodes
 * ReturnType tipically double for f(y) interpolated point
 */
template <class ReturnType, class InnerType> //class è come typename, vuole un tipo
concept InterpolateCompatibleIndex
    = requires(ReturnType t, const InnerType &in, index_t i, double w) {
         { in[i] }; //l'operazione deve compilare
         { t += in[i] * w } -> std::same_as<ReturnType &>; //l'operazione += restituisce un riferimento a t es double&, questo per usarlo in espressioni o fare concatenazioni di +=
      } || requires(ReturnType t, const InnerType &in, size_t i, double w) {
         { in[i] };
         { t += in[i] * w } -> std::same_as<ReturnType &>;
      };

// "Element has .Evaluate(args...) and that result can be accumulated like before"
/*Es funzione a parametro fissato z=3 x->f(x,z) o funzione a due variabili discretizzabile
in x e valutabile esattamente in z. Quindi Return Type double f(x,z) 
e InnerType funzioni definite con le CLASSI*/
template <class ReturnType, class InnerType, class... Args>
concept InterpolateCompatibleEvaluate
    = requires(ReturnType t, const InnerType &in, index_t i, double w, Args &&...args) {
         { in[i].Evaluate(std::forward<Args>(args)...) };   //forward per passare i valori come Ivalue o temporanei, altrimenti li passa come Ivalue dentro la funzione sempre
         { t += in[i].Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      } || requires(ReturnType t, const InnerType &in, size_t i, double w, Args &&...args) {
         { in[i].Evaluate(std::forward<Args>(args)...) };
         { t += in[i].Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      };

// Stessa cosa ma con std::vector<std::function<double(double)>> dove ogni elemento in[i] può chiamare l'operatore () es in[i](x,y)
template <class ReturnType, class InnerType, class... Args>
concept InterpolateCompatibleFunctor
    = requires(ReturnType t, const InnerType &in, index_t i, double w, Args &&...args) {
         { in[i](std::forward<Args>(args)...) };
         { t += in[i](std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      } || requires(ReturnType t, const InnerType &in, std::size_t i, double w, Args &&...args) {
         { in[i](std::forward<Args>(args)...) };
         { t += in[i](std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      };

// per fare "overloading" di Template functions, il requires così sceglie quale dei tre soddisfa, per interpolate in realtà si userà if constexpr per generare la funzione con i parametri giusti
template <class ReturnType, class InnerType, class... Args>
concept InterpolateCompatible = InterpolateCompatibleIndex<ReturnType, InnerType>
                             || InterpolateCompatibleEvaluate<ReturnType, InnerType, Args...>
                             || InterpolateCompatibleFunctor<ReturnType, InnerType, Args...>;

/**
 * @brief Checks if the container is indexable as a vector of vectors
 *
 * @tparam Container The container to be checked
 *
 * @warning Index types supported are only size_t and index_t
 */
template <class Container>
concept Index2DVecVec = requires(const Container &c, index_t i, index_t j) {
   { c[i][j] };
} || requires(const Container &c, index_t i, size_t j) {
   { c[i][j] };
} || requires(const Container &c, size_t i, index_t j) {
   { c[i][j] };
} || requires(const Container &c, size_t i, size_t j) {
   { c[i][j] };
};

/**
 * @brief Checks if the container is indexable as an Eigen::Matrix
 *
 * @tparam Container The container to be checked
 *
 * @warning Index types supported are only size_t and index_t
 */

 //Per interpolazioni in due varibili f(x_i,y_j)
template <class Container>
concept Index2DMat = requires(const Container &c, index_t i, index_t j) {
   { c(i, j) };
} || requires(const Container &c, index_t i, size_t j) {
   { c(i, j) };
} || requires(const Container &c, size_t i, index_t j) {
   { c(i, j) };
} || requires(const Container &c, size_t i, size_t j) {
   { c(i, j) };
};

template <class Container, class... Args>
concept Index2DVecVecEvaluate = requires(const Container &c, index_t i, index_t j, Args &&...args) {
   { c[i][j].Evaluate(std::forward<Args>(args)...) };
} || requires(const Container &c, index_t i, size_t j, Args &&...args) {
   { c[i][j].Evaluate(std::forward<Args>(args)...) };
} || requires(const Container &c, size_t i, index_t j, Args &&...args) {
   { c[i][j].Evaluate(std::forward<Args>(args)...) };
} || requires(const Container &c, size_t i, size_t j, Args &&...args) {
   { c[i][j].Evaluate(std::forward<Args>(args)...) };
};

template <class Container, class... Args>
concept Index2DMatEvaluate = requires(const Container &c, index_t i, index_t j, Args &&...args) {
   { c(i, j).Evaluate(std::forward<Args>(args)...) };
} || requires(const Container &c, index_t i, size_t j, Args &&...args) {
   { c(i, j).Evaluate(std::forward<Args>(args)...) };
} || requires(const Container &c, size_t i, index_t j, Args &&...args) {
   { c(i, j).Evaluate(std::forward<Args>(args)...) };
} || requires(const Container &c, size_t i, size_t j, Args &&...args) {
   { c(i, j).Evaluate(std::forward<Args>(args)...) };
};

template <class ReturnType, class InnerType>
concept InterpolateCompatible2DIndex
    = (Index2DMat<InnerType>  && (requires(ReturnType t, const InnerType &in, index_t i, index_t j, double w) {
         { t += in(i, j) * w } -> std::same_as<ReturnType &>;
      } || requires(ReturnType t, const InnerType &in, index_t i, size_t j, double w) {
         { t += in(i, j) * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, index_t j, double w) {
         { t += in(i, j) * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, size_t j, double w) {
         { t += in(i, j) * w } -> std::same_as<ReturnType &>;
      })) || (Index2DVecVec<InnerType>  && (requires(ReturnType t, const InnerType &in, index_t i, index_t j, double w) {
         { t += in[i][j] * w } -> std::same_as<ReturnType &>;
      } || requires(ReturnType t, const InnerType &in, index_t i, size_t j, double w) {
         { t += in[i][j] * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, index_t j, double w) {
         { t += in[i][j] * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, size_t j, double w) {
         { t += in[i][j] * w } -> std::same_as<ReturnType &>;
      })) ;

template <class ReturnType, class InnerType, class... Args>
concept InterpolateCompatible2DEvaluate
    = (Index2DMatEvaluate<InnerType, Args...>  && (requires(ReturnType t, const InnerType &in, index_t i, index_t j, double w, Args&&...args) {
         { t += in(i, j).Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      } || requires(ReturnType t, const InnerType &in, index_t i, size_t j, double w, Args&&...args) {
         { t += in(i, j).Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, index_t j, double w, Args&&...args) {
         { t += in(i, j).Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, size_t j, double w, Args&&...args) {
         { t += in(i, j).Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      })) || (Index2DVecVecEvaluate<InnerType, Args...>  && (requires(ReturnType t, const InnerType &in, index_t i, index_t j, double w, Args&&...args) {
         { t += in[i][j].Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      } || requires(ReturnType t, const InnerType &in, index_t i, size_t j, double w, Args&&...args) {
         { t += in[i][j].Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, index_t j, double w, Args&&...args) {
         { t += in[i][j].Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      }|| requires(ReturnType t, const InnerType &in, size_t i, size_t j, double w, Args&&...args) {
         { t += in[i][j].Evaluate(std::forward<Args>(args)...) * w } -> std::same_as<ReturnType &>;
      })) ;

template <class ReturnType, class InnerType, class... Args>
concept InterpolateCompatible2D = InterpolateCompatible2DIndex<ReturnType, InnerType>
                               || InterpolateCompatible2DEvaluate<ReturnType, InnerType, Args...>;

/**
 * @brief Checks if the class K provides the 4 required static double->double functions:
 *        tis, tis_d, tps, tps_d
 *        that are required to be interpreted as a PIM struct (Physical Interpolation Map)
 *
 * @tparam PIM The type to be checked
 */
template <class K>
concept isPIM = requires(double x) {
   { K::tis(x) } -> std::same_as<double>;
   { K::tis_d(x) } -> std::same_as<double>;
   { K::tps(x) } -> std::same_as<double>;
   { K::tps_d(x) } -> std::same_as<double>;
};

} // namespace cpt
} // namespace Interpolation
