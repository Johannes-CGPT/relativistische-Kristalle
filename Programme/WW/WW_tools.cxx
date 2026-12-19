// Datei:   WW_tools.cxx
// Datum:   30.07.2013
// Autor:   JT
// Bezug:   WW_int
//
// zuletzt geändert: 
//=================================================================================
#include "WW_tools.hxx"


//======================
// Allgemeine Funktionen
//======================
double gamma (const Array<double,1>& P)
{
	double g;
	g = sqrt(1 + SP(P,P) );
	return(g);
}
//=================================================================================
//=================================================================================
double minimum(const double x, const double y)
{
	double min;
	if (x <= y) min = x;
	else		min = y;

	return(min);
}
//=================================================================================
//=================================================================================
double maximum(const double x, const double y)
{
	double max;
	if (x <= y) max = y;
	else		max = x;

	return(max);
}
//=================================================================================
//=================================================================================
double sign(const double f)
{
	double s;
	if (f == 0)
	{
		s = 1.0;
	}
	else
	{
		s = f/abs(f);
	}
	return(s);
}
//=================================================================================
//=================================================================================
string Int2String ( const int number )
{
  ostringstream oss;
  oss<< number;
  return oss.str();
}
//=================================================================================
//=================================================================================
string Double2String ( const double number )
{
  ostringstream oss;
  oss<< number;
  return oss.str();
}
//=================================================================================
//=================================================================================
Array<double,1> VECabs(const Array<double,1>& Vec)
{
	Array<double,1> ABS(Vec.extent(0));

	for ( int i = Vec.lbound(0); i <= Vec.ubound(0); i++)
	{
		ABS(i) = abs(Vec(i));
	}

	return( ABS );
}
//=================================================================================
//=================================================================================
double char2double ( const char *p )
{
  stringstream ss( p );
  double result; 
  ss>> result;
 
  return (result);
}
//=================================================================================
//=================================================================================
int char2int ( const char *p )
{
  stringstream ss( p );
  int result; 
  ss>> result;
 
  return (result);
}
//=================================================================================
//=================================================================================
double Round(double Zahl, int Stellen) 
{ 
    double v[] = { 1, 10, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8 };  // mgl. verlängern 
    return floor(Zahl * v[Stellen] + 0.5) / v[Stellen]; 
}
//=================================================================================
//=================================================================================
double SP( const Array<double,1>& A, const Array<double,1>& B)
{
	firstIndex i;
	double sp = sum(A(i)*B(i));

	return(sp);
}
//=================================================================================
//=================================================================================
void VP( const Array<double,1>& A, const Array<double,1>& B, Array<double,1>& AxB)
{
	AxB(0)	= A(1)*B(2) - A(2)*B(1);
	AxB(1)	= A(2)*B(0) - A(0)*B(2);
	AxB(2)	= A(0)*B(1) - A(1)*B(0);
}
//=================================================================================
//=================================================================================
double norm( const Array<double,1>& Vec )
{
	firstIndex i;
	double norm = sqrt(sum(Vec(i)*Vec(i)));

	return (norm);
}
//=================================================================================
//=================================================================================
double mean_dist( const Array<double,1>& y0, const int l, const int N, const int num_proc )
{
	double mean_dist = 0.0;
	Array<double,1> mean_vec(6*N);
	mean_vec = 0.0;

	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> _y(l+1);
		Array<double,1>	r_i(3),	r_j(3);
		Array<double,1>	dist(3);

		double min_dis = 1.0;
		double norm_dist = 0.0;

		#pragma omp critical
		{
			_y		= y0;
			dist	= 0.0;
		}

		r_i		= _y(Range(i+3,i+5));

		for (int j=0; j<=l; j+=6)
		{
			if ( j != i)
			{
				r_j			= _y(Range(j+3,j+5));							
				dist		= r_i - r_j;
				norm_dist	= norm(dist);
				min_dis		= min(min_dis, norm_dist);
			}
		}

		#pragma omp critical
		{
			mean_vec(i) = min_dis;
		}
	}

	mean_dist = sum(mean_vec)/N;
	

	return(mean_dist);
}
//=================================================================================
//=================================================================================
double diameter( const Array<double,1>& y0, const int l, const int N, const int num_proc )
{
	double diam = 0.0;

	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> _y(l+1);
		Array<double,1>	r_i(3),	r_j(3), dist(3);

		double max_dis	 = 0.0;
		double norm_dist = 0.0;

		#pragma omp critical
		{
			_y		= y0;
		}

		dist	= 0.0;
		r_i		= _y(Range(i+3,i+5));
		
		for (int j=0; j<=l; j+=6)
		{
			if ( j != i)
			{
				r_j			= _y(Range(j+3,j+5));
				
				dist		= r_i - r_j;
				norm_dist	= norm(dist);
				max_dis		= max(max_dis, norm_dist);
			}
		}

		#pragma omp critical
		{
			diam = max(diam, max_dis);
		}
	}

	//ofstream test;
	//test.open("tempX.dat");
	//test << 0 << " " << 0 << " ";
	//for (int i=y0.lbound(0); i<=y0.ubound(0); i++)
	//{
	//	test << y0(i) << " ";
	//}
	//test << endl;
	//test.close();
		

	return(diam);
}
//=================================================================================
//=================================================================================
int num_shift( const Array<double,1>& y0, const Array<double,1>& y1, const double mean )
{
	int num = 0;
	Array<double,1> dist;

	for (int i=y1.lbound(0); i<=y1.ubound(0); i++)
	{
		dist = y1(Range(i+4,i+5)) - y0(Range(i+4,i+5));

		if ( norm(dist) > mean ) num++;
	}

	return(num);
}
//=================================================================================
//=================================================================================
int filament( const Array<double,1>& y0, const int l, const int N, const int num_proc, Array<double,2>& STRUC )
{
	// Elektronen klassifizieren
	//==========================
	double dd = 0.01*diameter( y0, l, N, num_proc );
	cout << "diam = " << dd*100.0 << endl;
	cout << "dd = " << dd << endl;
	
	Array<int,1> in_pos(6*N);
	in_pos = 0;					// 0-isoliert | 1-linkes Ende | 2-rechtes Ende | 3-Mitte

	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic) firstprivate(dd)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> _y(l+1);
		Array<double,1>	r_i(3),	r_j(3), dist(3);
		
		double	d_L = 10.0, 
				d_R = 10.0;
		
		#pragma omp critical
		{
			_y		= y0;
		}

		dist = 0.0;
		r_i  = _y(Range(i+3,i+5));

		int pos = 0;			

		for (int j=0; j<=l; j+=6)
		{
			if ( j != i)
			{
				r_j	 = _y(Range(j+3,j+5));							
				dist = r_i - r_j;

				if ( dist(0) > 0 && norm(dist) < d_L )	d_L = norm(dist);
				if ( dist(0) < 0 && norm(dist) < d_R )	d_R = norm(dist);
			}
		}

		if ( d_L < dd && d_R < dd ) pos = 3;
		else
		{
			if ( d_L < dd )			pos = 2;
			if ( d_R < dd )			pos = 1;
		}		

		#pragma omp critical
		{
			in_pos(i) = pos;
		}
	}

	
	// Zusammensetzung der Filamente
	//==============================
	int n_fil = 0;
	for (int i=0; i<=l; i+=6)
	{	
		if ( in_pos(i) == 1 )	n_fil++;
	}
	cout << "n_fil = " << n_fil << endl;


	Array<double, 2> FIL(n_fil,7);
	
	int i_fil = 0;
	for (int i=0; i<=l; i+=6)
	{	
		if ( in_pos(i) == 1 )
		{
			FIL(i_fil,Range(0,2)) = y0(Range(i+3,i+5));
			i_fil++;
		}
	}

	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic) firstprivate(dd)
	for ( i_fil=0; i_fil<n_fil; i_fil++)
	{
		Array<double, 1> cur_pos(3), _y(l+1);
		#pragma omp critical
		{
			_y		= y0;
			cur_pos = FIL(i_fil,Range(0,2));
		}		

		Array<double,1>	dist(3);
		dist = 0.0;

		Array<double,1>	r_i(3);
		r_i = 0.0;

		int ii  = 1;
		int fin = 0;		

		while (fin == 0)
		{
			for (int i=0; i<=l; i+=6)
			{					
				if (in_pos(i) > 1 && fin == 0)
				{
					r_i	 = _y(Range(i+3,i+5));
					dist = cur_pos - r_i;

					if ( norm(dist) < dd && dist(0) < 0.0 )
					{
						cur_pos = r_i;
						if ( in_pos(i) == 3 )	ii++;
						if ( in_pos(i) == 2 )	fin = 1;
					}
				}
			}
		}

		#pragma omp critical
		{
			FIL(i_fil,3)			= ii;
			FIL(i_fil,Range(4,6))	= cur_pos;
		}
	}


	// Längenanalyse der Filamente
	//============================
	double	L_min	= 10.0;
	double	L_mean	= 0.0;
	double	L_max	= 0.0;
	int		N_FIL	= 0;

	for ( i_fil=0; i_fil<n_fil; i_fil++)
	{
		if ( FIL(i_fil,3) >= 4 )
		{
			Array<double,1>	dist(3);
			dist(Range::all()) = FIL(i_fil,Range(0,2)) - FIL(i_fil,Range(4,6));
			double L = norm(dist);

			L_min = min(L_min,L);
			L_max = max(L_max,L);

			L_mean += L;
			N_FIL++;
		}
	}
	L_mean /= N_FIL;

	cout << "L_min  = " << L_min << endl;
	cout << "L_mean = " << L_mean << endl;
	cout << "L_max = " << L_max << endl;
	cout << "N_FIL = " << N_FIL << endl;
	
	STRUC(0,0) = L_min; STRUC(0,1) = L_mean; STRUC(0,2) = L_max;

	for ( i_fil=1; i_fil <= n_fil; i_fil++)
	{
		STRUC(i_fil,Range::all()) = FIL(i_fil-1,Range::all());
	}

	return(n_fil);
}
//=================================================================================
//=================================================================================


//===========================================================================================================
// right-hand-sids for rk4step, rk4step and tracer für einzelnen Teilchen
//===========================================================================================================
void rk4step(const Array<double,1>& y0, Array<double,1>& y1, Array<int,1>& NO, const double t, const double dt, const double R, const double V, const double q, const double R2, const double lambda_WW, 
				const int l, const int WW, const int num_proc)
{
	// y0(i+0) = px0 , y0(i+1) = py0, y0(i+2) = pz0, y0(i+3) = xi0, y0(i+4) = y0, y0(i+5) = z0
	// y1(i+0) = px1 , y1(i+1) = py1, y1(i+2) = pz1, y1(i+3) = xi1, y1(i+4) = y1, y0(i+5) = z1

	Array<double,1> y(l+1),
					k01(l+1),
					k1(l+1),
					k02(l+1),
					k2(l+1),
					k03(l+1),
					k3(l+1),
					k04(l+1),
					k4(l+1);	

					y = 0.0;
					k01 = 0.0;
					k1 = 0.0;
					k02 = 0.0;
					k2 = 0.0;
					k03 = 0.0;
					k3 = 0.0;
					k04 = 0.0;
					k4 = 0.0;
	
	// Bewegungsgleichungen
	//=====================
	for (int i=0; i<=l-1; i+=6)
	{
		if ( y0(i+3)*y0(i+3) + y0(i+4)*y0(i+4) + y0(i+5)*y0(i+5) > R2 )		NO(i) = 1;
		else																NO(i) = 0;
	}

	y = y0;
	if ( WW == 1 )	calc_WW(k01, NO, y, l, num_proc);
	k01 *= lambda_WW;	
	rhs(y, NO, k1, t, V, q);
	
	y = y0 + 0.5*(k1+k01)*dt;
	if ( WW == 1 )	calc_WW(k02, NO, y, l, num_proc);
	k02 *= lambda_WW;	
	rhs(y, NO, k2, t + 0.5*dt, V, q);
	
	y = y0 + 0.5*(k2+k02)*dt;
	if ( WW == 1 )	calc_WW(k03, NO, y, l, num_proc);
	k03 *= lambda_WW;	
	rhs(y, NO, k3, t + 0.5*dt, V, q);
	
	y = y0 + (k3+k03)*dt;
	if ( WW == 1 )	calc_WW(k04, NO, y, l, num_proc);
	k04 *= lambda_WW;	
	rhs(y, NO, k4, t + dt, V, q);
	
	y1 = y0 +	(k1	 + 2.0*k2  + 2.0*k3  + k4 )/6.0*dt;
	y1 +=		(k01 + 2.0*k02 + 2.0*k03 + k04)/6.0*dt;
}
//=================================================================================
//=================================================================================
void rk4step_2D(const Array<double,1>& y0, Array<double,1>& y1, Array<int,1>& NO, const double t, const double dt, const double R, const double V, const double q, const double R2, const double lambda_WW, 
				const int l, const int WW, const int num_proc)
{
	// y0(i+0) = px0 , y0(i+1) = py0, y0(i+2) = pz0, y0(i+3) = xi0, y0(i+4) = y0, y0(i+5) = z0
	// y1(i+0) = px1 , y1(i+1) = py1, y1(i+2) = pz1, y1(i+3) = xi1, y1(i+4) = y1, y0(i+5) = z1

	Array<double,1> y(l+1),
					k01(l+1),
					k1(l+1),
					k02(l+1),
					k2(l+1),
					k03(l+1),
					k3(l+1),
					k04(l+1),
					k4(l+1);	

					y = 0.0;
					k01 = 0.0;
					k1 = 0.0;
					k02 = 0.0;
					k2 = 0.0;
					k03 = 0.0;
					k3 = 0.0;
					k04 = 0.0;
					k4 = 0.0;
	
	// Bewegungsgleichungen
	//=====================
	for (int i=0; i<=l-1; i+=6)
	{
		if ( y0(i+3)*y0(i+3) + y0(i+4)*y0(i+4) + y0(i+5)*y0(i+5) > R2 )		NO(i) = 1;
		else																NO(i) = 0;
	}

	y = y0;
	if ( WW == 1 )	calc_WW(k01, NO, y, l, num_proc);
	k01 *= lambda_WW;	
	rhs_2D(y, NO, k1, t, V, q);
	
	y = y0 + 0.5*(k1+k01)*dt;
	if ( WW == 1 )	calc_WW(k02, NO, y, l, num_proc);
	k02 *= lambda_WW;	
	rhs_2D(y, NO, k2, t + 0.5*dt, V, q);
	
	y = y0 + 0.5*(k2+k02)*dt;
	if ( WW == 1 )	calc_WW(k03, NO, y, l, num_proc);
	k03 *= lambda_WW;	
	rhs_2D(y, NO, k3, t + 0.5*dt, V, q);
	
	y = y0 + (k3+k03)*dt;
	if ( WW == 1 )	calc_WW(k04, NO, y, l, num_proc);
	k04 *= lambda_WW;	
	rhs_2D(y, NO, k4, t + dt, V, q);
	
	y1 = y0 +	(k1	 + 2.0*k2  + 2.0*k3  + k4 )/6.0*dt;
	y1 +=		(k01 + 2.0*k02 + 2.0*k03 + k04)/6.0*dt;
}
//=================================================================================
//=================================================================================
void rhs(const Array<double,1>& y, const Array<int,1>& NO, Array<double,1>& k, const double t, const double V, const double q)
{
	// V0	= sqrt(1-1/(gamma0*gamma0));
	// Vr	= sqrt(1-1/(gammar*gammar));
	// dV	= Vr - V0;
	// V	= V0 + dV/2.0;
	// RPX  = -dV*R0/2.0;
	// dVPX = dV*dV/4.0;
	// q=-1 --> Elektron | q=+1 --> Positron
	
	for (int i=y.lbound(0); i<=y.ubound(0)-5; i+=6)
	{
		double g = gamma(y(Range(i+0,i+2)));
		if ( NO(i) == 0)
		{			
			k(i+0) = q*( (1.0+V)*y(i+3) - y(i+1)/g*y(i+4) - y(i+2)/g*y(i+5) )/4.0; // u.U. + q*R*dR/dt/4
			k(i+1) = q*( 1.0 + y(i+0)/g )*y(i+4)/4.0;
			k(i+2) = q*( 1.0 + y(i+0)/g )*y(i+5)/4.0;
			k(i+3) = y(i+0)/g - V;
			k(i+4) = y(i+1)/g;
			k(i+5) = y(i+2)/g;
		}
		else
		{
			k(Range(i,i+2)) = 0.0;
			k(i+3)			=  y(i+0)/g - V;
			k(i+4)			=  y(i+1)/g;
			k(i+5)			=  y(i+2)/g;
		}
	}	
}
//=================================================================================
//=================================================================================
void rhs_2D(const Array<double,1>& y, const Array<int,1>& NO, Array<double,1>& k, const double t, const double V, const double q)
{
	// V0	= sqrt(1-1/(gamma0*gamma0));
	// Vr	= sqrt(1-1/(gammar*gammar));
	// dV	= Vr - V0;
	// V	= V0 + dV/2.0;
	// RPX  = -dV*R0/2.0;
	// dVPX = dV*dV/4.0;
	// q=-1 --> Elektron | q=+1 --> Positron
	
	for (int i=y.lbound(0); i<=y.ubound(0)-5; i+=6)
	{
		double g = gamma(y(Range(i+0,i+2)));
		if ( NO(i) == 0)
		{			
			k(i+0)  = 0.0;
			k(i+1) = q*( 1.0 + y(i+0)/g )*y(i+4)/4.0;
			k(i+2) = q*( 1.0 + y(i+0)/g )*y(i+5)/4.0;
			k(i+3)  = 0.0;
			k(i+4) = y(i+1)/g;
			k(i+5) = y(i+2)/g;
		}
		else
		{
			k(Range(i,i+2)) = 0.0;
			k(i+3)			=  0.0;
			k(i+4)			=  y(i+1)/g;
			k(i+5)			=  y(i+2)/g;
		}
	}	
}
//=================================================================================
//=================================================================================
double calc_H(const Array<double,1>& y0, const int WW, const int num_proc, const int l, const double V, const double Lambda_WW, const double R)
{
	double H = 0.0;

	#pragma omp parallel num_threads(num_proc) reduction(+:H)
	#pragma omp for schedule(dynamic)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> p_i(3), v_i(3), v_j(3), r_i(3), r_j(3);
		Array<double,1>	dist(3), normal(3);
		Array<double,1> _y(l+1);
		double			norm_dist;

		#pragma omp critical
		{
			_y		= y0;
			dist	= 0.0;
			normal	= 0.0;
		}
			
		p_i = _y(Range(i,i+2));
		v_i = p_i/gamma(p_i);
		r_i = _y(Range(i+3,i+5));

		H += gamma(p_i) + (1+V)*( SP(r_i,r_i) - R*R )/8.0 - V*p_i(0);

		if ( WW == 1 )
		{
			for (int j=i+6; j<=l; j+=6)
			{
				p_i = _y(Range(j,j+2));
				v_j = p_i/gamma(p_i);			
				r_j = _y(Range(j+3,j+5));
							
				dist		= r_i - r_j;
				norm_dist	= norm(dist);				
				normal		= dist/norm_dist;

				H += Lambda_WW*( 2.0 - SP(v_i,v_j) - SP(v_i,normal)*SP(v_j,normal) )/norm_dist;
			}
		}
	}

	return(H);
}
//=================================================================================
//=================================================================================
void calc_WW(Array<double,1>& k0, const Array<int,1>& NO, const Array<double,1>& y0, const int l, const int num_proc)
{
	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> _k(6), _y(l+1);
		Array<double,1>	v_i(3),	v_j(3);
		Array<double,1>	r_i(3),	r_j(3);
		Array<double,1>	p_i(3),	p_j(3);
		Array<double,1>	dist(3), normal(3);
		Array<int, 1>	_NO(l+1);

		double	norm_dist, norm_dist_2, 
				gamma_i, gamma_j, nodi,
				SPin, SPjn, SPij;

		#pragma omp critical
		{
			_NO		= NO;
			_y		= y0;
			_k		= 0.0;
			dist	= 0.0;
			normal	= 0.0;
		}

		if ( _NO(i) == 0)
		{
			for (int j=0; j<=l; j+=6)
			{
				p_i		= _y(Range(i,i+2));
				gamma_i = gamma(p_i);
				v_i		= p_i/gamma_i;
				r_i		= _y(Range(i+3,i+5));

				if ( _NO(j) == 0 && j != i)
				{
					p_j			= _y(Range(j,j+2));
					gamma_j		= gamma(p_j);
					v_j			= p_j/gamma_j;
					r_j			= _y(Range(j+3,j+5));
							
					dist		= r_i - r_j;
					norm_dist	= norm(dist);
					norm_dist_2 = norm_dist*norm_dist;
					normal		= dist/norm_dist;
					nodi		= norm_dist*gamma_i;

					SPin		= SP(v_i,normal);
					SPjn		= SP(v_j,normal);
					SPij		= SP(v_i,v_j);

					_k(Range(3,5)) += ( -v_j - SPjn*normal + SPij*v_i + SPin*SPjn*v_i )/nodi;
														
					_k(0) += SP(r_i,_k(Range(3,5)))/4.0;

					_k(Range(0,2)) += 2.0*normal/norm_dist_2;
					_k(Range(0,2)) -= ( SPij + 3.0*SPin*SPjn )*normal/norm_dist_2;

					_k(Range(0,2)) += ( v_j(0) + SPjn*dist(0)/norm_dist )*r_i/(4.0*nodi);

					_k(Range(0,2)) -= ( SPij + SPin*SPjn )*v_i(0)*r_i/(4.0*nodi);

					_k(Range(0,2)) += ( SPjn*v_i + SPin*v_j )/norm_dist_2;
				}
			}

			#pragma omp critical
			{
				k0(Range(i,i+5)) = _k;
			}
		}
	}
}
//=================================================================================
//=================================================================================
void grad_H(Array<double,1>& k0, const Array<double,1>& y0, const int l, const int num_proc)
{
	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> _k(6), _y(l+1);
		Array<double,1>	v_i(3),	v_j(3);
		Array<double,1>	r_i(3),	r_j(3);
		Array<double,1>	p_i(3),	p_j(3);
		Array<double,1>	dist(3), normal(3);

		double	norm_dist, norm_dist_2, 
				gamma_i, gamma_j, nodi,
				SPin, SPjn, SPij;

		#pragma omp critical
		{
			_y		= y0;
			_k		= 0.0;
			dist	= 0.0;
			normal	= 0.0;
		}

		for (int j=0; j<=l; j+=6)
		{
			p_i		= _y(Range(i,i+2));
			gamma_i = gamma(p_i);
			v_i		= p_i/gamma_i;
			r_i		= _y(Range(i+3,i+5));

			if ( j != i)
			{
				p_j			= _y(Range(j,j+2));
				gamma_j		= gamma(p_j);
				v_j			= p_j/gamma_j;
				r_j			= _y(Range(j+3,j+5));
							
				dist		= r_i - r_j;
				norm_dist	= norm(dist);
				norm_dist_2 = norm_dist*norm_dist;
				normal		= dist/norm_dist;
				nodi		= norm_dist*gamma_i;

				SPin		= SP(v_i,normal);
				SPjn		= SP(v_j,normal);
				SPij		= SP(v_i,v_j);

				_k(Range(3,5)) += ( -v_j - SPjn*normal + SPij*v_i + SPin*SPjn*v_i )/nodi;
														
				_k(Range(0,2)) -= 2.0*normal/norm_dist_2;
				_k(Range(0,2)) += ( SPij + 3.0*SPin*SPjn )*normal/norm_dist_2;
					
				_k(Range(0,2)) -= ( SPjn*v_i + SPin*v_j )/norm_dist_2;
			}

			#pragma omp critical
			{
				k0(Range(i,i+5)) = _k;
			}
		}
	}
}
//=================================================================================
//=================================================================================
double grad_H_sep(Array<double,1>& k0, const Array<double,1>& y0, const int l, const int num_proc, Array<double,1>& dt)
{
	double diam1 = 0.0;
	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> _k(6), _y(l+1);
		Array<double,1>	v_i(3),	v_j(3);
		Array<double,1>	r_i(3),	r_j(3);
		Array<double,1>	p_i(3),	p_j(3);
		Array<double,1>	dist(3), normal(3);

		double	norm_dist, norm_dist_2, 
				gamma_i, gamma_j, nodi,
				SPin, SPjn, SPij,
				min_dis, max_dis;

		#pragma omp critical
		{
			_y		= y0;
		}

		_k		= 0.0;
		dist	= 0.0;
		normal	= 0.0;
		max_dis = 0.0;

		min_dis = 1.0;
		for (int j=0; j<=l; j+=6)
		{
			p_i		= _y(Range(i,i+2));
			gamma_i = gamma(p_i);
			v_i		= p_i/gamma_i;
			r_i		= _y(Range(i+3,i+5));

			if ( j != i)
			{
				p_j			= _y(Range(j,j+2));
				gamma_j		= gamma(p_j);
				v_j			= p_j/gamma_j;
				r_j			= _y(Range(j+3,j+5));
							
				dist		= r_i - r_j;
				norm_dist	= norm(dist);
				norm_dist_2 = norm_dist*norm_dist;

				min_dis		= min(min_dis,norm_dist);
				max_dis		= max(max_dis,norm_dist);
	
				normal		= dist/norm_dist;
				nodi		= norm_dist*gamma_i;

				SPin		= SP(v_i,normal);
				SPjn		= SP(v_j,normal);
				SPij		= SP(v_i,v_j);

				_k(Range(3,5)) += ( -v_j - SPjn*normal + SPij*v_i + SPin*SPjn*v_i )/nodi;
														
				_k(Range(0,2)) -= 2.0*normal/norm_dist_2;
				_k(Range(0,2)) += ( SPij + 3.0*SPin*SPjn )*normal/norm_dist_2;
					
				_k(Range(0,2)) -= ( SPjn*v_i + SPin*v_j )/norm_dist_2;
			}
		
			#pragma omp critical
			{
				k0(Range(i,i+5)) = _k;
				dt(i)			 = min_dis;
				diam1			 = max( diam1 , max_dis );
			}
		}
	}

	return(diam1);
}
//=================================================================================
//=================================================================================
double calc_dt(const Array<double,1>& y0, const int l, const int num_proc, Array<double,1>& dt)
{
	double diam1 = 0.0;

	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int i=0; i<=l; i+=6)
	{	
		Array<double,1> _y(l+1);
		Array<double,1>	r_i(3),	r_j(3);
		Array<double,1>	dist(3);

		double	min_dis, norm_dist, max_dis;

		#pragma omp critical
		{
			_y		= y0;
		}

		dist	= 0.0;
		max_dis = 0.0;
		min_dis = 1.0;
		for (int j=0; j<=l; j+=6)
		{
			r_i		= _y(Range(i+3,i+5));

			if ( j != i)
			{
				r_j			= _y(Range(j+3,j+5));							
				dist		= r_i - r_j;
				norm_dist	= norm(dist);
				min_dis		= min(min_dis,norm_dist);
				max_dis		= max(max_dis,norm_dist);
			}
		}
		
		#pragma omp critical
		{
			dt(i)			 = min_dis;
			diam1			 = max( diam1 , max_dis );
		}
	}

	return(diam1);
}
