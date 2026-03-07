//------------------------------------------------------------------------------
// X L O G . H (double)
//
// Ein Datentyp für große positive (ganze) Zahlen.
// Der Wertebereich reicht von 0 bis ca. 10^(10^307).
// Gespeichert wird der natürliche Logarithmus.
//
// HINWEIS: Der Wert 0 wird als -inf gespeichert.
//------------------------------------------------------------------------------
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>
#include <xmmintrin.h>

extern "C" {
  using ExceptionFunction = long (__stdcall *)(unsigned long**);
  __declspec(dllimport) ExceptionFunction __stdcall SetUnhandledExceptionFilter(ExceptionFunction);
}

class xlog {
public:
  //---------------------------------------------------------------------------- Konstruktor
  constexpr xlog(uint64_t n = 0) : logarithm(n == 0 ? LOG_0 : n == 1 ? LOG_1 : std::log((double) n)) {}

  explicit constexpr xlog(double d)
    : logarithm(d >= 0.0 ? (d == 0.0 ? LOG_0 : std::log(d))
                         : []{volatile double z = 0.0; return z / z;}()) {}  // => FE_INVALID
  //---------------------------------------------------------------------------- Konverter
  explicit operator double() const { return std::exp(logarithm); }
  //---------------------------------------------------------------------------- Multiplikation
  xlog& operator *= (xlog rhs) {
    logarithm += rhs.logarithm;
    return *this;
  }
  friend xlog operator * (xlog lhs, xlog rhs) { return lhs *= rhs; }
  //---------------------------------------------------------------------------- Division
  xlog& operator /= (xlog rhs) {
    logarithm -= rhs.logarithm != LOG_0
               ? rhs.logarithm
               : []{volatile double z = 0; return 1.0 / z;}();  // => FE_DIVBYZERO
    return *this;
  }
  friend xlog operator / (xlog lhs, xlog rhs) { return lhs /= rhs; }
  //---------------------------------------------------------------------------- Addition
  xlog& operator += (xlog rhs) {
    if (rhs.logarithm != LOG_0) {
      double m = std::fmax(logarithm, rhs.logarithm);
      double d = std::fabs(logarithm - rhs.logarithm);
      logarithm = m + (d < BASE_CUT ? std::log1p(std::exp(-d)) : 0.0);
    }
    return *this;
  }
  xlog& operator += (std::vector<xlog>& rhs) { return *this += sum(rhs); }
  friend xlog operator + (xlog lhs, xlog rhs) { return lhs += rhs; }
  //---------------------------------------------------------------------------- Subtraktion
  xlog& operator -= (xlog rhs) {
    if (rhs.logarithm != LOG_0) {
      double minus_d = rhs.logarithm <= logarithm
                     ? rhs.logarithm -  logarithm
                     : []{volatile double z = 0.0; return z / z;}();  // => FE_INVALID
      if (minus_d > -BASE_CUT) {
        logarithm += std::log1p(-std::exp(minus_d));
      }
    }
    return *this;
  }
  xlog& operator -= (std::vector<xlog>& rhs) { return *this -= sum(rhs); }
  friend xlog operator - (xlog lhs, xlog rhs) { return lhs -= rhs; }
  //---------------------------------------------------------------------------- Potenzierung
  xlog& pow(uint64_t exp) {
    if (logarithm != LOG_0) {
      logarithm *= (double) exp;
    }
    return *this;
  }
  friend xlog pow(xlog base, uint64_t exp) { return base.pow(exp); }
  //---------------------------------------------------------------------------- Fakultät
  static xlog fakt(uint64_t n) {
    if (n < 2) return 1;
    return xlog{0,std::lgamma(n + 1)};
  }
  //---------------------------------------------------------------------------- Binomialkoeffizient
  static xlog binom(uint64_t n, uint64_t k) {
    if (k > n)            return 0;
    if (k == 0 || k == n) return 1;
    return xlog{0,std::lgamma(n + 1) - (std::lgamma(k + 1) + std::lgamma((n - k) + 1))};
  }
  //---------------------------------------------------------------------------- Vergleiche
  friend bool operator == (xlog lhs, xlog rhs) { return lhs.logarithm == rhs.logarithm; }
  friend bool operator >  (xlog lhs, xlog rhs) { return lhs.logarithm >  rhs.logarithm; }
  friend bool operator != (xlog lhs, xlog rhs) { return ! (lhs == rhs); }
  friend bool operator >= (xlog lhs, xlog rhs) { return ! (rhs >  lhs); }
  friend bool operator <  (xlog lhs, xlog rhs) { return   (rhs >  lhs); }
  friend bool operator <= (xlog lhs, xlog rhs) { return ! (lhs >  rhs); }
  //---------------------------------------------------------------------------- Ausgabe
  friend std::ostream& operator << (std::ostream& os, xlog x) {
    if (x.logarithm != LOG_0) {
      static constexpr double LOG10_e = 0.4342944819032518;
      double logarithm10 = x.logarithm * LOG10_e;
      double exponent10  = std::floor(logarithm10);
      double mantissa10  = std::pow(10, logarithm10 - exponent10);
      {
        const auto current_floatformat = std::cout.flags();
        const auto current_precision = std::cout.precision();

        os << std::defaultfloat << mantissa10 << 'e'
            << std::fixed << std::setprecision(0) << exponent10;

        std::cout.flags(current_floatformat);
        std::cout.precision(current_precision);
      }
    } else {
      os << 0;
    }
    return os;
  }
  //---------------------------------------------------------------------------- Quotient
  static xlog Q(xlog n, xlog d) { return n / d; }

private:
  //---------------------------------------------------------------------------- Konstruktor
  constexpr xlog(uint64_t, double l) : logarithm(l) {}
  //---------------------------------------------------------------------------- Summe
  static xlog sum(std::vector<xlog>& lst_val) {
    xlog val_max = 0;
    if (!lst_val.empty()) {
      if (lst_val.size() > 1) {
        auto it = std::max_element(lst_val.begin(), lst_val.end());
        val_max = *it;
        if (val_max.logarithm != LOG_0) {
          *it = lst_val.back();
          lst_val.pop_back();
          const double cut = BASE_CUT + std::log(static_cast<double>(lst_val.size()));
          double sum_exp = 0.0;
          for (const xlog val : lst_val) {
            double minus_d = val.logarithm - val_max.logarithm;
            if (minus_d > -cut) {
              sum_exp += std::exp(minus_d);
            }
          }
          val_max.logarithm += std::log1p(sum_exp);
        }
      } else {
        val_max = lst_val.at(0);
      }
    }
    return val_max;
  }
  //---------------------------------------------------------------------------- Konstanten
  static constexpr double LOG_0 = -std::numeric_limits<double>::infinity();
  static constexpr double LOG_1 = 0.0;
  static constexpr double BASE_CUT = 36.736800569677108;  // 53 * log(2)
  //---------------------------------------------------------------------------- Klassenvariablen
  inline static struct FPESetup {
    FPESetup() {
      _mm_setcsr(_mm_getcsr() & ~(_MM_MASK_INVALID | _MM_MASK_DIV_ZERO | _MM_MASK_OVERFLOW));
      SetUnhandledExceptionFilter([](unsigned long** code) -> long {
        #ifndef EXCEPTION_FLT_DIVIDE_BY_ZERO
        static constexpr unsigned long EXCEPTION_FLT_DIVIDE_BY_ZERO = 0xC000008EUL;
        #endif
        #ifndef EXCEPTION_FLT_INVALID_OPERATION
        static constexpr unsigned long EXCEPTION_FLT_INVALID_OPERATION = 0xC0000090UL;
        #endif
        #ifndef EXCEPTION_FLT_OVERFLOW
        static constexpr unsigned long EXCEPTION_FLT_OVERFLOW = 0xC0000091UL;
        #endif
        #ifndef EXCEPTION_CONTINUE_SEARCH
        static constexpr long EXCEPTION_CONTINUE_SEARCH = 0;
        #endif
        if (   **code == EXCEPTION_FLT_DIVIDE_BY_ZERO
            || **code == EXCEPTION_FLT_INVALID_OPERATION
            || **code == EXCEPTION_FLT_OVERFLOW) {
          static const char* why[] = { "Division durch Null", "", "Ergebnis negativ", "Ergebnis zu groß" };
          std::cerr << "\n[FP-EXCEPTION] " << why[**code - EXCEPTION_FLT_DIVIDE_BY_ZERO] << std::endl;
          std::exit(1);
        }
        return EXCEPTION_CONTINUE_SEARCH;
      });
    }
  } fpe_set_on;
  //---------------------------------------------------------------------------- Variablen
  double logarithm;
};
