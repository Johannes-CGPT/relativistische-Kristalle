// Datei:   TC_tools.cxx
// Datum:   20.05.2016
// Autor:   JT
// Bezug:   Tree_code
//
// zuletzt geändert: 
//=================================================================================
#include "TC_tools.hxx"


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



//===========================================================================================================
// right-hand-sids for rk4step, rk4step and tracer für einzelnen Teilchen
//===========================================================================================================
void rk4step(const Array<double,1>& y0, Array<double,1>& y1, const double t, const double dt, const int l, const double ax, const int e_max, const int num_proc)
{
	// y0(i+0) = px0 , y0(i+1) = py0, y0(i+2) = pz0, y0(i+3) = xi0, y0(i+4) = y0, y0(i+5) = z0, y0(i+6) = q0
	// y1(i+0) = px1 , y1(i+1) = py1, y1(i+2) = pz1, y1(i+3) = xi1, y1(i+4) = y1, y0(i+5) = z1, y0(i+6) = q1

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

	Array<int,2>	E(e_max,(l+1)/8);
	E = -1;
	sort_E(y0, E, l, ax, e_max, num_proc);
	

	// Bewegungsgleichungen
	//=====================
	y = y0;
	calc_WW(k01, y, E, l, num_proc);
	rhs(y, k1, t);
	
	y = y0 + 0.5*(k1+k01)*dt;
	calc_WW(k02, y, E, l, num_proc);
	rhs(y, k2, t + 0.5*dt);
	
	y = y0 + 0.5*(k2+k02)*dt;
	calc_WW(k03, y, E, l, num_proc);
	rhs(y, k3, t + 0.5*dt);
	
	y = y0 + (k3+k03)*dt;
	calc_WW(k04, y, E, l, num_proc);
	rhs(y, k4, t + dt);
	
	y1 = y0 +	(k1	 + 2.0*k2  + 2.0*k3  + k4 )/6.0*dt;
	y1 +=		(k01 + 2.0*k02 + 2.0*k03 + k04)/6.0*dt;
}
//=================================================================================
//=================================================================================
void rhs(const Array<double,1>& y, Array<double,1>& k, const double t)
{
	for (int i=y.lbound(0); i<=y.ubound(0)-7; i+=8)
	{
		double g = gamma(y(Range(i+0,i+2)));
		
		k(i+0) = 0.0;
		k(i+1) = 0.0;
		k(i+2) = 0.0;
		k(i+3) = y(i+0)/g - 1;
		k(i+4) = y(i+1)/g;
		k(i+5) = y(i+2)/g;
	}	
}
//=================================================================================
//=================================================================================
void calc_WW(Array<double,1>& k0, const Array<double,1>& y0, const Array<int,2>& E, const int l, const int num_proc)
{
	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int ie=0; ie<=E.ubound(0); ie++)
	{
		Array<double,1> _k(3), _y(l+1);
		Array<double,1>	v_i(3),	v_j(3);
		Array<double,1>	r_i(2),	r_j(2);
		Array<double,1>	p_i(3),	p_j(3);
		Array<double,1>	dist(2), WW(6);
		Array<int,1>	WW_list((l+1)/8);

		WW_list = -1;
		int i_max = 0;
		#pragma omp critical
		{	
			for ( i_max=WW_list.lbound(0); i_max <= WW_list.ubound(0); i_max++ ) 
			{				
				if ( E(ie,i_max) != -1 ) WW_list(i_max) = E(ie,i_max);
				else break;
			}

			_y	= y0;
		}		

		for(int ii=0; ii < i_max; ii++)
		{			
			int i = 8*WW_list(ii);

			double	norm_dist_2, gamma_i, gamma_j, q_i, q_j;

			_k		= 0.0;
			dist	= 0.0;
			p_i		= _y(Range(i,i+2));
			gamma_i = gamma(p_i);
			v_i		= p_i/gamma_i;
			r_i		= _y(Range(i+4,i+5));
			q_i 	= _y(i+6);
		
			for(int jj=ii+1; jj< i_max; jj++)				
			{
				int j = 8*WW_list(jj);

				p_j		= _y(Range(j,j+2));
				gamma_j	= gamma(p_j);
				v_j		= p_j/gamma_j;
				r_j		= _y(Range(j+4,j+5));
				q_j 	= _y(j+6);
						
				dist		= r_i - r_j;
				norm_dist_2 = norm(dist)*norm(dist);

				WW(0) = v_j(0)*dist(0);
				WW(1) = v_j(0)*dist(1);
				WW(2) = v_j(2)*dist(0);
				WW(3) = v_j(1)*dist(1);
				WW(4) =		   dist(0);
				WW(5) =		   dist(1);
								
				_k(0) += q_i*q_j*( v_i(1)*WW(0) + v_i(2)*WW(1) )/norm_dist_2;
				_k(1) += q_i*q_j*( WW(4) - v_i(2)*WW(2) - v_i(0)*WW(0) + v_i(2)*WW(3) )/norm_dist_2;
				_k(2) += q_i*q_j*( WW(5) - v_i(1)*WW(3) - v_i(0)*WW(1) + v_i(1)*WW(2) )/norm_dist_2;

				#pragma omp critical
				{
					k0(Range(i,i+2)) = +_k/_y(i+7);					
				}

				WW(0) = v_i(0)*dist(0);
				WW(1) = v_i(0)*dist(1);
				WW(2) = v_i(2)*dist(0);
				WW(3) = v_i(1)*dist(1);
				WW(4) =		   dist(0);
				WW(5) =		   dist(1);
								
				_k(0) += q_i*q_j*( v_j(1)*WW(0) + v_j(2)*WW(1) )/norm_dist_2;
				_k(1) += q_i*q_j*( WW(4) - v_j(2)*WW(2) - v_j(0)*WW(0) + v_j(2)*WW(3) )/norm_dist_2;
				_k(2) += q_i*q_j*( WW(5) - v_j(1)*WW(3) - v_j(0)*WW(1) + v_j(1)*WW(2) )/norm_dist_2;

				#pragma omp critical
				{
					k0(Range(j,j+2)) = -_k/_y(j+7);
				}
			}
		}
	}
}
//=================================================================================
//=================================================================================
void sort_E(const Array<double,1>& y0, Array<int,2>& E, const int l, const double ax, const int e_max, const int num_proc)
{
	#pragma omp parallel num_threads(num_proc)
	#pragma omp for schedule(dynamic)
	for (int ie=0; ie<=E.ubound(0); ie++)
	{
		int j = 0;
		for (int i=0; i <= l; i+=8)
		{
			int xe = int(ceil(y0(i+3)/(ax/double(e_max))));
			if ( xe > ie && xe <= ie+1 ) 
			{
				E(ie,j) = i/8;
				j++;
			}
		}		
	}
}