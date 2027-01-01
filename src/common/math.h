#ifndef MATH_H
#define MATH_H

#include "../global.h"
#include <cassert>
#include <cmath>
#include <numeric>
#include <immintrin.h>

namespace slmath
{

  //LDL^T solver
  class LDLT {
    static constexpr int INIT_LTL=0;
    static constexpr int ROW_SOLVE=0;
    public:
      explicit LDLT(int n)
      :n(n),L(n,vec1D(n)),D(n),invD(n),
      y(n),z(n)
      {
      }
      bool Factor(const vec2D &A, double nu)
      {
        const double eps = 1e-12;

        //factor overwrites lower L and D on success
        //L is invalid when failed
        if constexpr(INIT_LTL)
          for (int i = 0; i < n; ++i) {
            std::fill_n(std::begin(L[i]),i,0.0);
            L[i][i] = 1.0;
            D[i] = 0.0;
          }

        for (int j = 0; j < n; ++j) {

          double dj = A[j][j] + nu;
          for (int k = 0; k < j; ++k) {
            z[k]= L[j][k] * D[k];
            dj -= L[j][k] * z[k];
          }

          if (dj < eps)
            return false;

          const double invDj = 1.0/dj;
          D[j] = dj;
          invD[j]=invDj;

          for (int i = j + 1; i < n; ++i) {
            double lij = A[i][j];
            for (int k = 0; k < j; ++k)
              lij -= L[i][k] * z[k];
            L[i][j] = lij * invDj;
          }
        }
        return true;
      }

      void Solve(const vec1D& b, vec1D& x) {
        // solve L y = b
        for (int i = 0; i < n; ++i) {
          double s = b[i];
          for (int k = 0; k < i; ++k)
            s -= L[i][k] * y[k];
          y[i] = s;

          // Solve D z = y
          x[i] = y[i]*invD[i];
        }

        // Solve L^T x = z
        if constexpr(ROW_SOLVE) {
          // contiguous reads on L, repeated writes on x
          for (int k=n-1;k>=0;--k) {
            double xk = x[k];
            for (int i=0;i<k;++i)
              x[i]-=L[k][i]*xk;
          }
        } else { //column read on L, local accum
          for (int i = n - 1; i >= 0; --i) {
            double s = x[i];
            for (int k = i + 1; k < n; ++k)
              s -= L[k][i] * x[k];
            x[i] = s;
          }
        }
      }
      private:
        int n;
        vec2D L;
        vec1D D,invD,y,z;
    };

  // inplace Cholesky
  // matrix must be positive definite and symmetric
  class Cholesky {
    public:
      explicit Cholesky(int n)
      :n(n),G(n,vec1D(n))
      {

      }
      int Factor(const vec2D &matrix,const double nu)
      {
        const double ftol=1E-8;
        for (int i=0;i<n;i++) //copy lower triangular matrix
          std::copy_n(begin(matrix[i]),i+1,begin(G[i]));

        for (int i=0;i<n;i++) {

          // off-diagonal
          for (int j=0;j<i;j++) {
            double sum=G[i][j];
            for (int k=0;k<j;k++) sum-=(G[i][k]*G[j][k]);
            G[i][j]=sum/G[j][j];
          }

          // diagonal
          double sum=G[i][i]+nu; //add regularization
          for (int k=0;k<i;k++) sum-=(G[i][k]*G[i][k]);
          if (sum>ftol) G[i][i]=std::sqrt(sum);
          else return 0;
        }
        return 1;
      }
      void Solve(const vec1D &b,vec1D &x) const
      {
        for (int i=0;i<n;i++) {
          double sum=b[i];
          for (int j=0;j<i;j++) sum-=(G[i][j]*x[j]);
          x[i]=sum/G[i][i];
        }
        for (int i=n-1;i>=0;i--) {
          double sum=x[i];
          for (int j=i+1;j<n;j++) sum-=(G[j][i]*x[j]);
          x[i]=sum/G[i][i];
        }
      }
      int n;
      vec2D G;
  };

  inline void axpy(double a,span_cf64 x,std::span<double> y)
  {
    assert(x.size()==y.size());
    for (std::size_t i=0;i<x.size();++i)
      y[i]+=a*x[i];
  }

  // inner-product of x and y
  inline double dot(span_cf64 x,span_cf64 y)
  {
    assert(x.size()==y.size());
    const std::size_t n=x.size();
    double total=0.0;
    std::size_t i=0;

    if constexpr(SACCfg::USE_AVX2) {
      if (n>=SACCfg::AVX2_MINN)
      {
        __m256d sum1 = _mm256_setzero_pd();
        __m256d sum2 = _mm256_setzero_pd();
        for (;i + 8 <= n;i += 8)
        {
          __m256d vx1 = _mm256_loadu_pd(&x[i]);
          __m256d vy1 = _mm256_loadu_pd(&y[i]);
          sum1 = _mm256_fmadd_pd(vx1, vy1, sum1);
          __m256d vx2 = _mm256_loadu_pd(&x[i + 4]);
          __m256d vy2 = _mm256_loadu_pd(&y[i + 4]);
          sum2 = _mm256_fmadd_pd(vx2, vy2, sum2);
        }
        sum1 = _mm256_add_pd(sum1, sum2);
        alignas(32) double buffer[4];
        _mm256_store_pd(buffer, sum1);
        total = buffer[0] + buffer[1] + buffer[2] + buffer[3];
      }
    }

    total += std::transform_reduce(cbegin(x)+i,cend(x),cbegin(y)+i,0.0,
                                   std::plus<>(),std::multiplies<>());
    return total;
  }

  // calculate powersum for NLMS
  inline double calc_s2pow(span_cf64 x,span_cf64 powtab)
  {
    const std::size_t n=x.size();
    double spow=0.0;
    std::size_t i=0;

    if constexpr(SACCfg::USE_AVX2) {
      //powtab is assumed to be correctly aligned
      if (n>=SACCfg::AVX2_MINN) {
        __m256d sum_vec = _mm256_setzero_pd();
        for (; i + 4 <= n; i += 4) {
          __m256d x_vec = _mm256_loadu_pd(&x[i]);
          __m256d pow_vec = _mm256_load_pd(&powtab[i]);
          __m256d x_squared = _mm256_mul_pd(x_vec, x_vec);
          sum_vec = _mm256_fmadd_pd(pow_vec, x_squared, sum_vec);
        }

        alignas(32) double buffer[4];
        _mm256_store_pd(buffer, sum_vec);
        spow = buffer[0] + buffer[1] + buffer[2] + buffer[3];
      }
    }

    spow += std::transform_reduce(cbegin(x)+i,cend(x),cbegin(powtab)+i,0.0,
                                  std::plus<>(),[](double xi, double pi) { return pi * (xi * xi);});

    return spow;
  }


  // vector = matrix * vector
  inline vec1D mul(const vec2D &m,const vec1D &v)
  {
    vec1D v_out(m.size());
    for (std::size_t i=0;i<m.size();i++)
      v_out[i]=slmath::dot(m[i],v);
    return v_out;
  }

  // output vector = matrix * vector overload
  inline void mul(const vec2D &m,const vec1D &v,vec1D &v_out)
  {
    for (std::size_t i=0;i<m.size();i++)
      v_out[i]=slmath::dot(m[i],v);
  }

  // vector = scalar * vector
  inline vec1D mul(const double s,const vec1D &v)
  {
    vec1D v_out(v.size());
    for (std::size_t i=0;i<v.size();i++)
      v_out[i]=s*v[i];
    return v_out;
  }

  // matrix = matrix  * matrix
  inline vec2D mul(const vec2D &m1, const vec2D &m2)
  {
    vec2D m_out(m1.size(), vec1D(m2[0].size()));
    for (int j=0;j<(int)m_out.size();j++)
      for (int i=0;i<(int)m_out[0].size();i++)
      {
        double sum=0;
        for (int k=0;k<(int)m2.size();k++)
          sum += m1[j][k]*m2[k][i];
        m_out[j][i] = sum;
      }
    return m_out;
  }

  //vector s1*v1 + s2*v2
  inline vec1D mul_add(double s1,const vec1D &v1,double s2,const vec1D &v2)
  {
    assert(v1.size()==v2.size());
    vec1D v_out(v1.size());
    for (std::size_t i=0;i<v1.size();i++) {
      v_out[i] = s1*v1[i] + s2*v2[i];
    }
    return v_out;
  }

  // matrix s1*m1 + s2*m2
  inline vec2D mul_add(double s1,const vec2D &m1,double s2,const vec2D &m2)
  {
   assert(m1.size()==m2.size());
   vec2D m_out(m1.size());
   for (std::size_t j=0;j<m1.size();j++)
     m_out[j] = mul_add(s1,m1[j],s2,m2[j]);

   return m_out;
  }

  // outer product of u*v^T
  inline vec2D outer(const vec1D &u,const vec1D &v)
  {
    int nrows=u.size();
    int ncols=v.size();
    vec2D m_out(nrows, vec1D(ncols));
    for (int j=0;j<nrows;j++)
      for (int i=0;i<ncols;i++)
        m_out[j][i]=u[j]*v[i];
    return m_out;
  }

};

#endif

