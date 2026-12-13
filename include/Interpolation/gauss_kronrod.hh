#pragma once

#include "Interpolation/default.hh"
#include <queue>
#include <iostream>

#define GK_VERSIONE_PROF 0
/*mettere a 1 per avere risultato K con errore riscalato per K. Nella mia versione ho risultato K
ma errore sovrastimato |K-G| che andrebbe bene per errore su G
*/

namespace Interpolation
{

namespace cpt
{
/*N dispari, N = 2k + 1: N/2 = k + 0.5 e (N−1)/2 = k. Stesso arrotondamento per difetto.
N pari, N = 2k: N/2 = k, mentre (N−1)/2 = k − 0.5 diventa k − 1. e per N_pari = punti gauss + 1 voglio k per includere il centro*/
template <typename Rule, std::size_t N>
concept IsGKRule = requires(Rule r) {
   { r.size } -> std::convertible_to<size_t>;
   requires std::same_as<decltype(r.x_gk), const std::array<double, N>>;
   requires std::same_as<decltype(r.w_g), const std::array<double, N / 2>>; //al posto di (N-1) / 2 così w_g ha metà elementi per i positivi + posto per il centro
   requires std::same_as<decltype(r.w_gk), const std::array<double, N>>;         // N/2 arrotonda per difetto quindi ok anche per N dispari
};

} // namespace cpt

struct GK_21 {
   constexpr static size_t size = 11;  //constexpr perchè in IsGKRule deve controllare il tipo in compilazione array<double, N> al variare di N varia il tipo
   const static std::array<double, 11> x_gk; //static perchè membri della classe inizializzati uguali per tutti gli oggetti o disponibili accedendo alla classe per tipo GK21::x_gk
   const static std::array<double, 5> w_g;
   const static std::array<double, 11> w_gk;
};

//numero di punti >0 salvati + il centro per kronrod gli altri punti sono i simmetrici -x_i
// size = n+1 con n punti di gauss e 2n+1 punti di kronrod
struct GK_41 {
   constexpr static size_t size = 21;
   const static std::array<double, 21> x_gk;
   const static std::array<double, 10> w_g;
   const static std::array<double, 21> w_gk;
};

struct GK_61 {
   constexpr static size_t size = 31;
   const static std::array<double, 31> x_gk;
   const static std::array<double, 15> w_g;
   const static std::array<double, 31> w_gk;
};


template <typename Rule>
requires cpt::IsGKRule<Rule, Rule::size>
struct GaussKronrod {
// Alias del tipo della regola: rende accessibile dall'esterno la regola usata
// da questo integratore (es. GaussKronrod<GK_21>::rule_t è GK_21).
// È un membro di tipo: esiste solo in compilazione, non occupa memoria negli oggetti,
// e si usa con :: tramite la classe, senza creare un integratore.
   using rule_t = Rule;

      
   
   struct Result {
      double res; // Estimated value of the integral
      double err; // Estimated absolute error
      };


   /**
    * @brief Same as integrate() (see below), but also returns the estimated global error
    *
    * @return Result {res, err}
    */
   static Result integrate_err(const std::function<double(double)> &fnc, double a, double b,
                               double toll_rel = 1.0e-6, double toll_abs = 1.0e-10,
                               std::size_t max_refine = 200000, std::size_t max_intervals = 300000);

   /**
    * @brief Same as integrate_rec() (see below), but also returns the estimated global error
    *
    * @return Result {res, err}
    */
   static Result integrate_rec_err(const std::function<double(double)> &fnc, double a, double b,
                                   double toll_rel = 1.0e-6, double toll_abs = 1.0e-10,
                                   std::size_t max_refine = 200000,
                                   std::size_t max_intervals = 300000, std::size_t max_depth = 50);


   /**
    * @brief Integrate the input function over an interval
    *
    * @param fnc The function to be integrated
    * @param a The lower limit of the integral
    * @param b The upper limit of the integral
    * @param toll_rel The maximum relative error accepted
    * @param toll_abs The maximum absolute error accepted
    * @return double
    */
   
   static double integrate(const std::function<double(double)> &fnc, double a, double b,
                           double toll_rel = 1.0e-6, double toll_abs = 1.0e-10,
                           std::size_t max_refine = 200000, std::size_t max_intervals = 300000);

   static double integrate_rec(const std::function<double(double)> &fnc, double a, double b,
                               double toll_rel = 1.0e-6, double toll_abs = 1.0e-10,
                               std::size_t max_refine = 200000, std::size_t max_intervals = 300000,
                               std::size_t max_depth = 50);

private:

   struct Eval {
      double res, err;
   };
   struct Item {
      Eval e;
      double low, high;
   };
   struct ByErrAbsMax {
      bool operator()(const Item &lhs, const Item &rhs) const
      {
         return lhs.e.err < rhs.e.err;
      }
   };
   using PQ = std::priority_queue<Item, std::vector<Item>, ByErrAbsMax>;

   static Eval gauss_kronrod_simplified(const std::function<double(double)> &fnc, double a,
                                        double b);
};



namespace details {
constexpr double _LOCAL_DBL_MIN_     = 2.2250738585072014e-308; //disponibili in compilazione ma anche const qui va bene
constexpr double _1e8_LOCAL_DBL_MIN_ = 2.2250738585072014e-300;
constexpr double _LOCAL_DBL_EPSILON_ = 2.2204460492503131e-16;
constexpr double _LOCAL_DBL_MAX_     = 1.7976931348623157e+308;

// static: ogni .cc che include l'header ha una sua copia privata → niente definizioni multiple al link.
// inline: non serve per il link (basta static), ma evita l'avviso -Wunused-function
//         nei .cc che includono l'header senza usare la funzione.
// (#pragma once in cima all'header evita invece di includerlo due volte nello stesso .cc.)
//
// Restituisce true se [a1, b2], con punto medio a2, è troppo piccolo per essere diviso:
// gli estremi coincidono con il punto medio entro la precisione dei double.
static inline bool subinterval_too_small(double a1, double a2, double b2)
{
   const double tmp = (1 + _LOCAL_DBL_EPSILON_) * (std::fabs(a2) + _LOCAL_DBL_MIN_);
   return std::fabs(a1) <= tmp && std::fabs(b2) <= tmp;
}

}

#if GK_VERSIONE_PROF

namespace details{
   
   static inline double rescale_error(double err, const double result_abs, const double result_asc)
{
   if (result_asc != 0. && err != 0.) {
      double t = (200 * err / result_asc);
      err      = result_asc * std::min(t * std::sqrt(t), 1.);
   }
   if (result_abs > _LOCAL_DBL_MIN_ / (50 * _LOCAL_DBL_EPSILON_)) {
      double min_err = 50 * _LOCAL_DBL_EPSILON_ * result_abs;
      if (min_err > err) return min_err;
      else return err;
   }

   return err;
}

}

template <typename Rule>
requires cpt::IsGKRule<Rule, Rule::size>
auto GaussKronrod<Rule>::gauss_kronrod_simplified(const std::function<double(double)> &fnc,
                                                  double a, double b) -> GaussKronrod<Rule>::Eval
{
   const size_t n               = Rule::size;
   const double center          = 0.5 * (a + b);
   const double half_length     = 0.5 * (b - a);
   const double abs_half_length = std::fabs(half_length);
   const double f_center        = fnc(center);

   std::array<double, Rule::size> a_fv1{};
   std::array<double, Rule::size> a_fv2{};

   double result_gauss   = 0;
   double result_kronrod = f_center * Rule::w_gk[n - 1];
   double result_abs     = std::fabs(result_kronrod);
   double result_asc     = 0.;

   if constexpr (Rule::size % 2 == 0) result_gauss = f_center * Rule::w_g[n / 2 - 1];

   for (size_t j = 0, jtw = 1; j < (n - 1) / 2; j++, jtw += 2) {
      const double abscissa  = half_length * Rule::x_gk[jtw];
      const double fv1       = fnc(center - abscissa);
      const double fv2       = fnc(center + abscissa);
      const double fsum      = fv1 + fv2;
      a_fv1[jtw]             = fv1;
      a_fv2[jtw]             = fv2;
      result_gauss          += Rule::w_g[j] * fsum;
      result_kronrod        += Rule::w_gk[jtw] * fsum;
      result_abs            += Rule::w_gk[jtw] * (std::fabs(fv1) + std::fabs(fv2));
   }

   for (size_t j = 0; j < n - 1; j += 2) {
      const double abscissa  = half_length * Rule::x_gk[j];
      const double fv1       = fnc(center - abscissa);
      const double fv2       = fnc(center + abscissa);
      a_fv1[j]               = fv1;
      a_fv2[j]               = fv2;
      result_kronrod        += Rule::w_gk[j] * (fv1 + fv2);
      result_abs            += Rule::w_gk[j] * (std::fabs(fv1) + std::fabs(fv2));
   }

   double mean = result_kronrod * 0.5;
   result_asc  = Rule::w_gk[n - 1] * std::fabs(f_center - mean);

   for (size_t j = 0; j < n - 1; j++) {
      result_asc += Rule::w_gk[j] * (std::fabs(a_fv1[j] - mean) + std::fabs(a_fv2[j] - mean));
   }


   result_kronrod *= half_length;
   result_gauss   *= half_length;
   result_abs     *= abs_half_length;
   result_asc     *= abs_half_length;

   double err = std::fabs(result_kronrod - result_gauss);

   return Eval{.res = result_kronrod, .err = details::rescale_error(err, result_abs, result_asc)};
}

#else

template <typename Rule>
requires cpt::IsGKRule<Rule, Rule::size>
auto GaussKronrod<Rule>::gauss_kronrod_simplified(const std::function<double(double)> &fnc, double a,
                                        double b) -> Eval 
{
                               
   const size_t n               = Rule::size;
   const double center          = 0.5 * (a + b);
   const double half_length     = 0.5 * (b - a);
   const double f_center        = fnc(center);

   double result_gauss   = 0;
   double result_kronrod = f_center * Rule::w_gk[n - 1]; //in GK l'ultimo valore è quello del centro t=0

   if constexpr (Rule::size % 2 == 0) result_gauss = f_center * Rule::w_g[n / 2 - 1];
   // se size =g+1 pari, g dispari, allora gauss ha il punto nel centro

   for( size_t k = 0, g = 0; k < n-1; k++ ){

      const double abscissa = half_length * Rule::x_gk[k];
      const double f1       = fnc(center - abscissa);
      const double f2       = fnc(center + abscissa);

      result_kronrod += Rule::w_gk[k] * (f1 + f2);
      if( (k + 1) % 2 == 0 ){
         result_gauss += Rule::w_g[g] * (f1 + f2);
         g++;
      }

   }

   result_kronrod *= half_length; //jacobiano
   result_gauss   *= half_length;
   double err = std::fabs( result_kronrod - result_gauss );

   return Eval{ .res = result_kronrod, .err = err };
}

#endif

/*Integrate usa gauss_kronrod_simplified a pezzi dividendo l'intervallo in più pezzi dove
l'errore si concentra e applicando la regola GK Rule lì, l'errore diminuisce con l'aumentare
dei sottointervalli
*/

/**
    * @brief Integrate the input function over an interval with a GLOBAL error control
    *
    * At each step the subinterval with the largest error estimate
    * is bisected, until the SUM of all error estimates satisfies
    * max(toll_abs, toll_rel * |total result|).
    *
    * @param fnc           The function to be integrated
    * @param a             The lower limit of the integral
    * @param b             The upper limit of the integral
    * @param toll_rel      The maximum relative error accepted on the total result
    * @param toll_abs      The maximum absolute error accepted on the total result
    * @param max_refine    Maximum number of bisections
    * @param max_intervals Maximum number of subintervals stored at the same time
    * @return double
    */

template <typename Rule>
requires cpt::IsGKRule<Rule, Rule::size>
auto GaussKronrod<Rule>::integrate_err(const std::function<double(double)> &fnc, double A, double B,
                                     double toll_rel, double toll_abs,
                                     std::size_t max_refine, std::size_t max_intervals) -> Result //auto vuole sapere il tipo di ritorno per confrontarlo con la dichiarazione nella classe
{

PQ pq;

double curr_res = 0.0; // K
double curr_err = 0.0; // errore

size_t too_small_cnt = 0; /*quante volte subinterval_too_small dà true, quindi un intervallo
con errore grande è troppo piccolo per essere suddiviso e distinguere gli estremi al limite
dei double
*/
size_t warning_threshold = 1; //quando mi dà gli avvisi per too_small_count


{
      Eval e = gauss_kronrod_simplified(fnc, A, B);
      pq.emplace(Item{.e = e, .low = A, .high = B});
      curr_res += e.res;
      curr_err += e.err;

} //inizializzo con i primi valori su tutto [A,B],namespace vuoto così e muore qui

   bool converged = false;
   bool stopped = false;

   for (size_t iters = 0; iters < max_refine; iters++){

      if (!std::isfinite(curr_res)) {
            throw std::runtime_error("[GaussKronrod::integrate_err]: result is NaN or inf, "
                                       "the integrand doesn't give meaningful values in the domain");
      }


      if (!std::isfinite(curr_err)) {
         throw std::runtime_error("[GaussKronrod::integrate_err]: current error "
                                       "NaN or inf");
      }

      const double tolerance = std::max(toll_abs, toll_rel * std::fabs(curr_res));
      if (curr_err <= tolerance){
         converged = true;
         break;
      }

      //   Tolleranza mista:
      //   err <= toll_abs   oppure   err <= toll_rel * |I|
      //   solo relativa: fallisce se I ~ 0 (es. funzioni oscillanti che si cancellano),
      //   perché toll_rel*|I| ~ 0 è irraggiungibile -> uso toll_abs;
      //   solo assoluta: fallisce se |I| è molto grande (es. 1e12 con toll_abs = 1e-10
      //   richiede precisione relativa 1e-22 < epsilon dei double) -> toll_rel si adatta alla scala.
      if (pq.empty()){
         
         std::cerr << "[GaussKronrod::integrate_err]: tolerance not reached, "
                << too_small_cnt << " intervals too small to be divided "
                << " (error = " << curr_err 
                << ", requested tolerance = " << tolerance << ")\n";
         stopped = true;
         break;
       } //se la coda è vuota e tutti gli intervalli sono troppo piccoli

      if (pq.size() > max_intervals) {
            std::cerr << "[GaussKronrod::integrate_err]: max intervals reached ("
             << max_intervals << "), current error = " << curr_err
             << ", requested tolerance = " << tolerance << ")\n";
         
         stopped = true;
         break;
      }
      
      Item current = pq.top();
      pq.pop();

      double a1, b1, a2, b2;

      a1 = current.low;
      b1 = 0.5 * (current.low + current.high);
      a2 = b1;
      b2 = current.high;

      
      if (details::subinterval_too_small(a1, b1, b2)) {
         // Do not push back the interval, so that is no longer in the queue for
         // further, useless, refinements. Do not update the total result so that
         // this interval has its contribution 'frozen'
         if ((++too_small_cnt) == warning_threshold) {
               std::cerr << "[GaussKronrod::integrate_err]: " << too_small_cnt
                << " too small intervals to be divided within the double precision"
                << "\n";

            warning_threshold *= 10; // 1, 10, 100, 1000...
            
         }
         continue;
      }

      Eval first  = gauss_kronrod_simplified(fnc, a1, b1);
      Eval second = gauss_kronrod_simplified(fnc, a2, b2);

      pq.emplace(Item{.e = first, .low = a1, .high = b1});
      pq.emplace(Item{.e = second, .low = a2, .high = b2});

      curr_res += first.res + second.res - current.e.res;
      curr_err += first.err + second.err - current.e.err;


   } //for
  
    // The for loop can end because it reaches a break, so it's stopped = true, and has their own warning
    // Otherwise if it converges = true or if it reaches max_refine. This covers the third case
   if (!converged && !stopped) {
    //Control on last cycle. As the convergence control is at the beginning of the for,
    // and it's not reached if the last iteration makes the integral converge.
      const double tolerance = std::max(toll_abs, toll_rel * std::fabs(curr_res));
      if (curr_err > tolerance){
      std::cerr << "[GaussKronrod::integrate_err]: max_refine reached = " << max_refine
                 << ", error = " << curr_err << ", requested tolerance = " << tolerance << "\n";
      }
   }
   
   return Result{.res = curr_res, .err = curr_err};
} //Integrate_err

template <typename Rule>
requires cpt::IsGKRule<Rule, Rule::size>
double GaussKronrod<Rule>::integrate(const std::function<double(double)> &fnc, double A, double B,
                                     double toll_rel, double toll_abs,
                                     std::size_t max_refine, std::size_t max_intervals)
{
   return integrate_err(fnc, A, B, toll_rel, toll_abs, max_refine, max_intervals).res;
}


/**
    * @brief Integrate with a local error strategy
    *
    * each subinterval is bisected until its own error stimate satisfies
    * emax(toll_abs, toll_rel * |local result|).
    * the global error is not controlled: with N accepted subintervals it can grow up to N times the local tolerance.
    *
    * 
    * @param fnc           The function to be integrated
    * @param a             The lower limit of the integral
    * @param b             The upper limit of the integral
    * @param toll_rel      The maximum relative error accepted on each subinterval
    * @param toll_abs      The maximum absolute error accepted on each subinterval
    * @param max_refine    Maximum number of total bisections
    * @param max_intervals Maximum number of subintervals stored at the same time
    * @param max_depth     Maximum bisection depth of a subinterval (at depth d its width is (b - a) / 2^d)
    * here important because the local error is controlled by emax(toll_abs, toll_rel * |local result|) and
    * local result decreases at each bisection so near a singularity I can never reach the relative tolerance
    * and the algorithm stop bisecting at local toll_abs. However the contribution of the integral on the
    * interval may be negligable comparet to the total integral so I am wasting resources.
    * In GaussKronrod<Rule>::Integrate I do not have this problem as when I bisect the control is on the
    * global error and the local error is already so small that the priority_queue never chooses it
    * @return double
    */

template <typename Rule>
requires cpt::IsGKRule<Rule, Rule::size>
auto GaussKronrod<Rule>::integrate_rec_err(const std::function<double(double)> &fnc, double A,
                                         double B, double toll_rel, double toll_abs,
                                         std::size_t max_refine, std::size_t max_intervals,
                                         std::size_t max_depth) -> Result

{

                 
// Like Item but with depth as additional argument
struct Inter {
      Eval e;
      double low, high;
      size_t depth;
   };


std::vector<Inter> stack;

double curr_res = 0;
double curr_err = 0;
size_t too_small_cnt = 0; //quante volte subinterval_too_small dà true
size_t warning_threshold = 1; //quando mi dà gli avvisi per too_small_count
size_t abandoned = 0;   // intervals dropped without reaching their tolerance (because too_small or max_depth reached)


//initialization
   {
      Eval e = gauss_kronrod_simplified(fnc, A, B);
      curr_res += e.res;
      curr_err += e.err;
      const double tolerance = std::max(toll_abs, toll_rel * std::fabs(e.res));
      if (e.err > tolerance) {   // va diviso solo se non rispetta la sua tolleranza
      stack.emplace_back(Inter{.e = e, .low = A, .high = B, .depth = 0});
   }
   }

for (size_t iters = 0; iters < max_refine; iters++) {

      if (stack.empty()) break; //All intervals are below tolerance, ok

      if (stack.size() > max_intervals) {

             std::cerr << "[GaussKronrod::integrate_rec_err]: max intervals reached ("
             << max_intervals << "), current GLOBAL error = " << curr_err
             << ", maybe requested LOCAL tolerance too low\n";
      
             break;
      }

      if (!std::isfinite(curr_res)) {
       throw std::runtime_error("[GaussKronrod::integrate_rec_err]: result is NaN o inf, "
                                       "the integrand doesn't give meaningful values in the domain");
      }


      if (!std::isfinite(curr_err)) {
         throw std::runtime_error("[GaussKronrod::integrate_rec_err]: current error "
                                       "NaN or inf");
      }

      Inter current = stack.back();
      stack.pop_back();

      double a1, b1, a2, b2;

      a1 = current.low;
      b1 = 0.5 * (current.low + current.high);
      a2 = b1;
      b2 = current.high;

      if (details::subinterval_too_small(a1, b1, b2)) {
         // Do not push back the interval, so that is no longer in the queue for
         // further, useless, refinements. Do not update the total result so that
         // this interval has its contribution 'frozen'
          abandoned++;
          if ((++too_small_cnt) == warning_threshold) {
               std::cerr << "[GaussKronrod::integrate_rec_err]: " << too_small_cnt
                << " too small intervals to be divided within the double precision"
                << "\n";

            warning_threshold *= 10; // 1, 10, 100, 1000...
            
         }
         continue;
      }

      if (current.depth >= max_depth) {
         abandoned++;
         // We subdivided too many times a single interval.
           std::cerr << "[GaussKronrod::integrate_rec_err]: max depth reached ("
             << max_depth << "), for the interval = [ " << current.low << ", " << current.high << " ]"
             << "\n";
         continue;
      }

      Eval first  = gauss_kronrod_simplified(fnc, a1, b1);
      Eval second = gauss_kronrod_simplified(fnc, a2, b2);

      double tolerance_1 = std::max(toll_abs, toll_rel * std::fabs(first.res));
      double tolerance_2 = std::max(toll_abs, toll_rel * std::fabs(second.res));

      // Push back in the stack only if tollerance is not reached.
      if (first.err > tolerance_1) {
         stack.emplace_back(Inter{.e = first, .low = a1, .high = b1, .depth = current.depth + 1});
      }
      if (second.err > tolerance_2) {
         stack.emplace_back(Inter{.e = second, .low = a2, .high = b2, .depth = current.depth + 1});
      }

      curr_res += first.res + second.res - current.e.res;
      curr_err += first.err + second.err - current.e.err;

   }

   // If the stack is not empty, max_refine has been reached. Even if the stack is empty I can have abandoned subintervals
   // without reaching tolerance because too small, or max depth reached
   if (!stack.empty() || abandoned > 0) {
      std::cerr << "[GaussKronrod::integrate_rec_err]: tolerance not reached on some subintervals: "
                << stack.size() << " left after max_refine, " << abandoned
                << " abandoned (too small / max depth); GLOBAL error = " << curr_err << "\n";
   }

   return Result{ .res = curr_res, .err = curr_err };

}



template <typename Rule>
requires cpt::IsGKRule<Rule, Rule::size>
double GaussKronrod<Rule>::integrate_rec(const std::function<double(double)> &fnc, double A,
                                         double B, double toll_rel, double toll_abs,
                                         std::size_t max_refine, std::size_t max_intervals,
                                         std::size_t max_depth)
{
return integrate_rec_err(fnc, A, B, toll_rel, toll_abs, max_refine, max_intervals, max_depth).res;
}


} // namespace Interpolation