-- OreExtTypeA1 params ['a', 'b', 'c', 'd'] consts {'p': 3}
relOreExtTypeA1 = (a,b,c,d) -> matrix{{(1),0,0,0,0,0,(a/c),0,0,(b/c),0,0,0,0,0,0},
  {0,(1),0,0,(1/a*b),0,0,0,0,0,(1/a*c),0,0,0,0,0},
  {0,0,(1),0,0,(1/b*c),0,0,(a/b),0,0,0,0,0,0,0},
  {0,0,0,(1),0,0,0,0,0,0,0,0,(-1/d),0,0,0},
  {0,0,0,0,0,0,0,(1),0,0,0,0,0,((p+1)/d),0,0},
  {0,0,0,0,0,0,0,0,0,0,0,(1),0,0,(-p/d),0}};
-- OreExtTypeA2 params ['a', 'b', 'c', 'd'] consts {'p': 3}
relOreExtTypeA2 = (a,b,c,d) -> matrix{{(1),0,0,0,0,0,((c+(b+p*a))/(c+((-p-1)*b+(-p-1)*a))),0,0,((c+(p*b+a))/(c+((-p-1)*b+(-p-1)*a))),0,0,0,0,0,0},
  {0,(1),0,0,((c+(p*b+a))/(c+(b+p*a))),0,0,0,0,0,((c+((-p-1)*b+(-p-1)*a))/(c+(b+p*a))),0,0,0,0,0},
  {0,0,(1),0,0,((c+((-p-1)*b+(-p-1)*a))/(c+(p*b+a))),0,0,((c+(b+p*a))/(c+(p*b+a))),0,0,0,0,0,0,0},
  {0,0,0,(1),0,0,0,0,0,0,0,0,(-1/d),0,0,0},
  {0,0,0,0,0,0,0,(1),0,0,0,0,0,((p+1)/d),0,0},
  {0,0,0,0,0,0,0,0,0,0,0,(1),0,0,(-p/d),0}};
-- OreExtTypeA3 params ['a', 'b', 'c', 'd'] consts {'p': 3}
relOreExtTypeA3 = (a,b,c,d) -> matrix{{(1),0,0,0,0,0,((c+(b+(-p-1)*a))/(c+(p*b+p*a))),0,0,((c+((-p-1)*b+a))/(c+(p*b+p*a))),0,0,0,0,0,0},
  {0,(1),0,0,((c+((-p-1)*b+a))/(c+(b+(-p-1)*a))),0,0,0,0,0,((c+(p*b+p*a))/(c+(b+(-p-1)*a))),0,0,0,0,0},
  {0,0,(1),0,0,((c+(p*b+p*a))/(c+((-p-1)*b+a))),0,0,((c+(b+(-p-1)*a))/(c+((-p-1)*b+a))),0,0,0,0,0,0,0},
  {0,0,0,(1),0,0,0,0,0,0,0,0,(-1/d),0,0,0},
  {0,0,0,0,0,0,0,(1),0,0,0,0,0,((p+1)/d),0,0},
  {0,0,0,0,0,0,0,0,0,0,0,(1),0,0,(-p/d),0}};
-- AlgebraSd1 params ['alpha', 'beta', 'd1', 'd2'] consts {}
relAlgebraSd1 = (alpha,beta,d1,d2) -> matrix{{(1),0,0,0,0,((-1/d1*d2-1)),0,0,0,0,(((alpha+1)/(beta-1)/d1*d2-1)),0,0,0,0,(((alpha*beta+1)/(beta-1)/d1*d2-1))},
  {0,(1),0,0,(1),0,0,0,0,0,0,(-1),0,0,(1),0},
  {0,0,(1),0,0,0,0,0,((beta-1)/(beta+1)),0,0,0,0,(-2*beta/(beta+1)),0,0},
  {0,0,0,(1),0,0,0,0,0,((2/(alpha+1)*beta+2*alpha/(alpha+1))/(beta+1)),0,0,(((-alpha+1)/(alpha+1)*beta+(alpha-1)/(alpha+1))/(beta+1)),0,0,0},
  {0,0,0,0,0,0,(1),0,0,(((-alpha+1)/(alpha+1)*beta+(alpha-1)/(alpha+1))/(beta+1)),0,0,((-2*alpha/(alpha+1)*beta-2/(alpha+1))/(beta+1)),0,0,0},
  {0,0,0,0,0,0,0,(1),(2/(beta+1)),0,0,0,0,((beta-1)/(beta+1)),0,0}};
-- AlgebraSd2 params ['alpha', 'beta', 'd1', 'd2'] consts {}
relAlgebraSd2 = (alpha,beta,d1,d2) -> matrix{{(1),0,0,0,0,(((alpha/(alpha+1)*beta+1/(alpha+1))*d2+(-1/(alpha+1)*beta+1/(alpha+1))*d1)/(d2+(-1/(alpha+1)*beta+1/(alpha+1))*d1)),0,0,0,0,((1/(alpha+1)*beta-1/(alpha+1))*d1/(d2+(-1/(alpha+1)*beta+1/(alpha+1))*d1)),0,0,0,0,(((-1/(alpha+1)*beta+1/(alpha+1))*d2+(-1/(alpha+1)*beta+1/(alpha+1))*d1)/(d2+(-1/(alpha+1)*beta+1/(alpha+1))*d1))},
  {0,(1),0,0,(1),0,0,0,0,0,0,(-1/alpha),0,0,(1/alpha),0},
  {0,0,(1),0,0,0,0,0,((beta-1)/(beta+1)),0,0,0,0,(2*beta/(beta+1)),0,0},
  {0,0,0,(1),0,0,0,0,0,((2*alpha/(alpha+1)*beta+2/(alpha+1))/(beta+1)),0,0,(((-alpha+1)/(alpha+1)*beta+(alpha-1)/(alpha+1))/(beta+1)),0,0,0},
  {0,0,0,0,0,0,(1),0,0,(((-alpha+1)/(alpha+1)*beta+(alpha-1)/(alpha+1))/(beta+1)),0,0,((-2/(alpha+1)*beta-2*alpha/(alpha+1))/(beta+1)),0,0,0},
  {0,0,0,0,0,0,0,(1),(-2/(beta+1)),0,0,0,0,((beta-1)/(beta+1)),0,0}};
-- AlgebraSd3 params ['alpha', 'beta', 'd1', 'd2'] consts {}
relAlgebraSd3 = (alpha,beta,d1,d2) -> matrix{{(1),0,0,0,0,(((alpha+1)/(beta-1)/d1*d2-1)),0,0,0,0,((-1/d1*d2-1)),0,0,0,0,(((alpha*beta+1)/(beta-1)/d1*d2-1))},
  {0,(1),0,0,(1),0,0,0,0,0,0,(1),0,0,(-1),0},
  {0,0,(1),0,0,0,0,0,((alpha+1)/(alpha-1)),0,0,0,0,(2*alpha/(alpha-1)),0,0},
  {0,0,0,(1),0,0,0,0,0,((2/(alpha-1)*beta+2*alpha/(alpha-1))/(beta-1)),0,0,(((-alpha-1)/(alpha-1)*beta+(-alpha-1)/(alpha-1))/(beta-1)),0,0,0},
  {0,0,0,0,0,0,(1),0,0,(((-alpha-1)/(alpha-1)*beta+(-alpha-1)/(alpha-1))/(beta-1)),0,0,((2*alpha/(alpha-1)*beta+2/(alpha-1))/(beta-1)),0,0,0},
  {0,0,0,0,0,0,0,(1),(2/(alpha-1)),0,0,0,0,((alpha+1)/(alpha-1)),0,0}};
-- AlgebraSd4 params ['alpha', 'beta', 'd1', 'd2'] consts {}
relAlgebraSd4 = (alpha,beta,d1,d2) -> matrix{{(1),0,0,0,0,(((-alpha*beta-1)/(beta-1)*d2+d1)/(d2+d1)),0,0,0,0,(-d1/(d2+d1)),0,0,0,0,(((-alpha-1)/(beta-1)*d2+d1)/(d2+d1))},
  {0,(1),0,0,(1),0,0,0,0,0,0,(-1/beta),0,0,(1/beta),0},
  {0,0,(1),0,0,0,0,0,((alpha+1)/(alpha-1)),0,0,0,0,(-2*alpha/(alpha-1)),0,0},
  {0,0,0,(1),0,0,0,0,0,((-2*alpha/(alpha-1)*beta-2/(alpha-1))/(beta-1)),0,0,(((-alpha-1)/(alpha-1)*beta+(-alpha-1)/(alpha-1))/(beta-1)),0,0,0},
  {0,0,0,0,0,0,(1),0,0,(((-alpha-1)/(alpha-1)*beta+(-alpha-1)/(alpha-1))/(beta-1)),0,0,((-2/(alpha-1)*beta-2*alpha/(alpha-1))/(beta-1)),0,0,0},
  {0,0,0,0,0,0,0,(1),(-2/(alpha-1)),0,0,0,0,((alpha+1)/(alpha-1)),0,0}};
-- AlgebraSd5 params ['alpha', 'beta', 'd1', 'd2'] consts {}
relAlgebraSd5 = (alpha,beta,d1,d2) -> matrix{{(1),0,0,0,0,(((alpha*beta+1)/(beta-1)/d1*d2-1)),0,0,0,0,((-1/d1*d2-1)),0,0,0,0,(((alpha+1)/(beta-1)/d1*d2-1))},
  {0,(1),0,0,(1),0,0,0,0,0,0,(-1),0,0,(1),0},
  {0,0,(1),0,0,0,0,0,((alpha-1)/(alpha+1)),0,0,0,0,(-2*alpha/(alpha+1)),0,0},
  {0,0,0,(1),0,0,0,0,0,(2*beta/(beta-1)),0,0,((beta+1)/(beta-1)),0,0,0},
  {0,0,0,0,0,0,(1),0,0,((beta+1)/(beta-1)),0,0,(2/(beta-1)),0,0,0},
  {0,0,0,0,0,0,0,(1),(2/(alpha+1)),0,0,0,0,((alpha-1)/(alpha+1)),0,0}};
-- AlgebraSd6 params ['alpha', 'beta', 'd1', 'd2'] consts {}
relAlgebraSd6 = (alpha,beta,d1,d2) -> matrix{{(1),0,0,0,0,(((-alpha-1)/(beta-1)*d2+d1)/(d2+d1)),0,0,0,0,(-d1/(d2+d1)),0,0,0,0,(((-alpha*beta-1)/(beta-1)*d2+d1)/(d2+d1))},
  {0,(1),0,0,(1),0,0,0,0,0,0,((alpha*beta+1)/(beta+alpha)),0,0,((-alpha*beta-1)/(beta+alpha)),0},
  {0,0,(1),0,0,0,0,0,((alpha-1)/(alpha+1)),0,0,0,0,(2*alpha/(alpha+1)),0,0},
  {0,0,0,(1),0,0,0,0,0,(-2/(beta-1)),0,0,((beta+1)/(beta-1)),0,0,0},
  {0,0,0,0,0,0,(1),0,0,((beta+1)/(beta-1)),0,0,(-2*beta/(beta-1)),0,0,0},
  {0,0,0,0,0,0,0,(1),(-2/(alpha+1)),0,0,0,0,((alpha-1)/(alpha+1)),0,0}};
