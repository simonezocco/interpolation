// Returns 0 if all the checks pass, 1 otherwise (for ctest)
#include <Interpolation/ogata.hh>
#include <cmath>
#include <iostream>
#include <vector>
int main()
{
   bool ok = true;

   //6 digit precision
   std::cout.precision(6);

   //The first zero of J_0 as McMahon expansion is asymptotic in m, m = 1 is the worst case
    {
        double exact    = J0_zero[0];
        double mcma    = Ogata::mcmahon_zero(0., 1);
        double newton  = Ogata::bessel_j_zero(0., 1);
        double err_mc   = std::abs(mcma - exact) / exact;
        double err_newt = std::abs(newton - exact) / exact;

      std::cout << "for first zero of J_0 McMahon relative error = " << err_mc
                << "   after Newton method relative error = " << err_newt << "\n";
   }

   //tabulated zeros of J_0 and J_1 against the computed ones
   {
        size_t n = std::size(J0_zero);
        std::vector<double> z0 = Ogata::bessel_j_zeros(0., n);
        std::vector<double> z1 = Ogata::bessel_j_zeros(1., n);

      double maxerr0 = 0., maxerr1 = 0.;
      for (size_t i = 0; i < n; i++) {
         maxerr0 = std::fmax(maxerr0, std::abs(z0[i] - J0_zero[i]) / J0_zero[i]);
         maxerr1 = std::fmax(maxerr1, std::abs(z1[i] - J1_zero[i]) / J1_zero[i]);
      }
      std::cout << "Comparing the first " << n << " zeros (computed vs tabulated):  max rel err for J_0 zeros = " << maxerr0 << "  for J_1 zeros = " << maxerr1 << "\n";

      if (maxerr0 > 1.e-10 ) {
        std::cout << "FAIL: J0 computed zeros differ from the tabulated ones by more than 1e-10\n";
        ok = false;
    }

     if (maxerr1 > 1.e-10 ) {
        std::cout << "FAIL: J1 computed zeros differ from the tabulated ones by more than 1e-10\n";
        ok = false;
    }

   }

   return ok ? 0 : 1;
}