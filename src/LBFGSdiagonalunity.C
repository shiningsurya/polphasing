#include "LBFGSdiagonalunity.hpp"

//#define DPRINT

#ifdef DPRINT
#include <iostream>
#endif

LBFGS::real_type  LBFGS::DiagonalUnpolarizedSolver::solve (uata_t& pkg) {

	void* vpkg  = static_cast<void*>(&pkg);

	/*
	 * Load unity_data_t::cgains into xpar
	*/
	loadgains ( pkg );


	/* solving */
	rcode = lbfgs(n, xpar, &cost, unpolarized, NULL, vpkg, &param);

	/*
	 * Save xpar_all into unity_data_t::cgains
	*/
	savegains (pkg);

  return cost;
}

LBFGS::real_type LBFGS::unpolarized (void *instance, const lbfgsfloatval_t *rgains, lbfgsfloatval_t *rgrad, const int n, const lbfgsfloatval_t step) {
	/*
	 * Solving for diagonal gains
	*/

	/* return this */
	real_type cost ( 0.0f );

	/* get data_t* ptr out of instance */
	const uata_t *pkg = reinterpret_cast<const uata_t*>(instance);

	/* zero out gradient */
	std::fill ( rgrad, rgrad + n, 0.0f );

	const int    ngains ( 2 * pkg->nantennas );

	/* populate complex gains vector */
	vc_type  cgains ( ngains, complex_type(0.0f, 0.0f) );
	for ( int igain = 0; igain < ngains; igain++ ) {
		cgains[igain]   = complex_type ( rgains[2*igain], rgains[2*igain+1] );
	}

	/* create complex grad vector */
	vc_type  grad ( ngains, complex_type(0.0f, 0.0f) );

	/* iterate over the polar baselines */
	for ( int ibl = 0; ibl < pkg->nbaselines; ibl++ ) {

		// fetch the antenna index
		const int iant1 ( pkg->iant1[ibl] );
		const int iant2 ( pkg->iant2[ibl] );

		// polarbaseline index
		const int pbl ( 4*ibl );

		// fetch complex data
		const complex_type dpqrr ( pkg->data[ pbl    ] );
		const complex_type dpqrl ( pkg->data[ pbl + 1] );
		const complex_type dpqlr ( pkg->data[ pbl + 2] );
		const complex_type dpqll ( pkg->data[ pbl + 3] );

		const complex_type cdpqrr ( conj ( dpqrr ) );
		const complex_type cdpqrl ( conj ( dpqrl ) );
		const complex_type cdpqlr ( conj ( dpqlr ) );
		const complex_type cdpqll ( conj ( dpqll ) );

		// fetch the parallactic angle skip
		const complex_type za ( pkg->zpar[iant1] );
		const complex_type zb ( pkg->zpar[iant2] );

		const complex_type cza ( conj ( za ) );
		const complex_type czb ( conj ( zb ) );

		const complex_type za2 ( za * za );
		const complex_type zb2 ( zb * zb );

		// set the gain indices
		const int iprr ( 2*iant1 );
		const int ipll ( 2*iant1 + 1 );

		const int iqrr ( 2*iant2 );
		const int iqll ( 2*iant2 + 1 );

		// fetch full gains for both antennas
		const complex_type gprr ( cgains[iprr] );
		const complex_type lprl ( pkg->lgains[iprr] );
		const complex_type lplr ( pkg->lgains[ipll] );
		const complex_type gpll ( cgains[ipll] );

		const complex_type cgprr ( conj ( gprr ) );
		const complex_type clprl ( conj ( lprl ) );
		const complex_type clplr ( conj ( lplr ) );
		const complex_type cgpll ( conj ( gpll ) );

		const complex_type gqrr ( cgains[iqrr] );
		const complex_type lqrl ( pkg->lgains[iqrr] );
		const complex_type lqlr ( pkg->lgains[iqll] );
		const complex_type gqll ( cgains[iqll] );

		const complex_type cgqrr ( conj ( gqrr ) );
		const complex_type clqrl ( conj ( lqrl ) );
		const complex_type clqlr ( conj ( lqlr ) );
		const complex_type cgqll ( conj ( gqll ) );

		// the following long expressions come from sympy
		// see :math_gradient_diagonal_unity.py:
		// see :math_gradient_diagonal_unity.stdout:
const complex_type g0 ( cgqrr ) ;
const complex_type g1 ( gprr*gqrr ) ;
const complex_type g2 ( g0*g1 ) ;
const complex_type g3 ( czb ) ;
const complex_type g4 ( g3*za ) ;
const complex_type g5 ( g4*gqll*lqlr ) ;
const complex_type g6 ( clprl ) ;
const complex_type g7 ( g6*lprl ) ;
const complex_type g8 ( cgqll ) ;
const complex_type g9 ( gprr*gqll ) ;
const complex_type g10 ( g8*g9 ) ;
const complex_type g11 ( clqlr ) ;
const complex_type g12 ( g11*lqlr ) ;
const complex_type g13 ( cza ) ;
const complex_type g14 ( g13*zb ) ;
const complex_type g15 ( g14*gqll ) ;
const complex_type g16 ( g6*lqrl ) ;
const complex_type g17 ( clqrl ) ;
const complex_type g18 ( g17*g2 ) ;
const complex_type g19 ( g7*lqrl ) ;
const complex_type g20 ( (g3 * g3)*(za * za) ) ;
const complex_type g21 ( g20*lprl ) ;
const complex_type g22 ( g21*lqlr ) ;
const complex_type g23 ( (g13 * g13)*(zb * zb) ) ;
const complex_type g24 ( g16*g23 ) ;
const complex_type g25 ( g11*g23 ) ;
const complex_type g26 ( g25*g6 ) ;
const complex_type g27 ( cgprr ) ;
const complex_type g28 ( g1*g27 ) ;
const complex_type g29 ( cgpll ) ;
const complex_type g30 ( gpll*lplr ) ;
const complex_type g31 ( clplr ) ;
const complex_type g32 ( g31*gqrr ) ;
const complex_type g33 ( g30*g32 ) ;
const complex_type g34 ( g17*gpll ) ;
const complex_type g35 ( gqrr*lqrl ) ;
const complex_type g36 ( g29*g35 ) ;
const complex_type g37 ( g14*g30 ) ;
const complex_type g38 ( g4*gpll ) ;
const complex_type g39 ( g4*lprl ) ;
const complex_type g40 ( g17*g28 ) ;
const complex_type g41 ( g23*g30 ) ;
const complex_type g42 ( g20*g32*g34 ) ;
const complex_type g43 ( gpll*gqll ) ;
const complex_type g44 ( g43*g8 ) ;
const complex_type g45 ( g0*g35 ) ;
const complex_type g46 ( g44*lplr ) ;
const complex_type g47 ( g12*g31 ) ;
const complex_type g48 ( g20*g31*lqlr ) ;
const complex_type g49 ( g29*g43 ) ;
const complex_type g50 ( g27*g9 ) ;
const complex_type g51 ( g49*lplr ) ;
	
		// gradients
grad[iprr] += -dpqrl*g15*g6 - dpqrl*g5 - dpqrr*g14*g16*gqrr - dpqrr*g4*gqrr + g10*g12 + g10*g22 + g10*g26 + g10*g7 + g18*g19 + g18*g21 + g2*g24 + g2 ;

grad[iqrr] += -g14*gprr*cdpqrr - g17*g38*cdpqlr - g17*g39*gprr*cdpqrr + g19*g40 + g21*g40 + g24*g28 + g28 + g29*g33 + g29*g42 + g34*g36 + g36*g41 - g37*cdpqlr ;

grad[ipll] += -dpqll*g15 - dpqll*g31*g5 - dpqlr*g14*g35 - dpqlr*g32*g4 + g0*g33 + g0*g42 + g25*g46 + g34*g45 + g41*g45 + g44*g48 + g44 + g46*g47 ;

grad[iqll] += -g11*g14*gprr*cdpqrl - g11*g37*cdpqll + g12*g50 + g22*g50 + g25*g51 + g26*g50 - g38*cdpqll - g39*gprr*cdpqrl + g47*g51 + g48*g49 + g49 + g50*g7 ;


		// update cost
		// only rr, rl, lr
		cost += std::norm ( dpqrr - gprr*lprl*za*cgqrr*clqrl*czb - gprr*zb*cgqrr*cza );
		cost += std::norm ( dpqrl - gprr*lprl*za*cgqll*czb - gprr*zb*cgqll*clqlr*cza );
		cost += std::norm ( dpqlr - gpll*lplr*zb*cgqrr*cza - gpll*za*cgqrr*clqrl*czb );
		cost += std::norm ( dpqll - gpll*lplr*zb*cgqll*clqlr*cza - gpll*za*cgqll*czb );

	} // iterate over baselines
	
	/* load complex grad into real and imaginary parts */
	for ( int igain = 0; igain < ngains; igain++ ) {
		const complex_type gg ( grad[igain] );
		rgrad[2*igain + 0] = gg.real();
		rgrad[2*igain + 1] = gg.imag();
	}

	return cost;
}
