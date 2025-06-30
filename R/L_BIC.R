L_BIC=function(K, Y, pred, tau, p_z){

  res_k=rq(Y~. ,tau, data = pred[,1:(K+p_z)], method = "fn")
  eps = residuals(res_k)
  rho = eps*ifelse(eps<0, tau-1, tau)
  n = length(Y)
  re=log(mean(rho))+(K+p_z+1)*log(n)/n
  return(re)

}
