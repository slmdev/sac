#include "wls.h"

//#define INIT_COV

//weighted least squares (WLS) using cholesky/LDL^T decomposition
//covariance matrix is an error weighted estimate of input vectors
WLS::WLS(int n,int kmax,double lambda,double nu,double beta_sum,double beta_pow,double beta_add)
:x(n),
decomp(n),
w(n),b(n),mcov(n,vec1D(n)),
n(n),kmax(kmax),lambda(lambda),nu(nu),
beta_pow(beta_pow),beta_add(beta_add),
esum(beta_sum),e2sum(lambda)
{
  km=0;
  #ifdef INIT_COV
    for (int i=0;i<n;i++) mcov[i][i]=nu;
  #endif
}

double WLS::Predict()
{
  return (pred=slmath::dot(x,w));
}

void WLS::UpdateCov(double val,double c)
{
  const double ff=(1.0-lambda)*c;
  for (int j=0;j<n;j++) {
    const double xj=x[j];
    // only update lower triangular
    for (int i=0;i<=j;i++)
      mcov[j][i]=lambda*mcov[j][i]+ff*(xj*x[i]);

    b[j]=lambda*b[j]+ff*(xj*val);
  }
}

void WLS::Update(double val)
{
  //running geometric sum of absolute prediction error
  const double e=val-pred;
  esum.Update(fabs(e));

  //generalized IRLS step, beta_pow=0->L2, beta_pow=1->L1
  const double c=pow(esum.Get()+beta_add,-beta_pow);
// update estimate of covariance matrix
  UpdateCov(val,c);
  e2sum.Update(c*e*e);

  km++;
  if (km>=kmax) {
    const double ridge=1E-8+(1.0-lambda)*(nu*e2sum.Get());
    if (decomp.Factor(mcov,ridge))
      decomp.Solve(b,w);
    km=0;
  }
}
