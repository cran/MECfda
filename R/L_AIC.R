L_AIC=function(K, Y, pred, tau, p_z){

  res_k=rq(Y~. ,tau, data = pred[,1:(K+p_z)], method = "fn")
  eps = residuals(res_k)
  rho = eps*ifelse(eps<0, tau-1, tau)
  n = length(Y)
  re=log(mean(rho))+2*(K+p_z+1)/n
  return(re)

}
