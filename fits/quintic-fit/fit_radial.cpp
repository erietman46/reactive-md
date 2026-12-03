// Task 1: Kp(T) from the dimer probability, fitted to JANAF
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <omp.h>
#include <random>
#include <vector>

// constants
const double P0 = 1e5;            // standard pressure (Pa)
const double kb = 1.380649e-23;   // Boltzmann constant (J/K)
const double Rg = 8.314462618;    // gas constant (J/mol/K)
const double sigma = 3.727e-10;   // particle diameter (m), Polat
const double eps_kb = 262.17;     // LJ well depth / kb (K), Polat

// New model geometry, all lengths in units of sigma.
const double anchor = 0.325;
double k0 = 0.5904;
double s_lo = 0.010779;
const double s_hi = 0.55;
double z_lo=0.010779;
double z_hi=0.069422;

// sampling settings
const int Nr = 1160;                      // number of centre distances
const double Size = 0.005;                // step in r
const int Maxbin = 65001;                // number of bins for s
const double BinSize = 0.0001;            // bin width for s
const double Isize = 1.0/BinSize;
int n_anchor_sample = 100000000;    // random patch pairs per r

// Each radial point has its own generator, seeded from (42, i), so the
// histogram is the same for any number of threads.

// Histogram[i][bin]: how often s fell in this bin at centre distance number i
std::vector<std::vector<int>> Histogram(Nr+1,std::vector<int>(Maxbin,0));

std::vector<std::vector<std::pair<double,double>>> bins(Nr+1);

struct Vec3 {
	double Bx, By, Bz;
};

// random point on the unit sphere
Vec3 random_unit_vector(std::mt19937& rng) {
	std::uniform_real_distribution<double> uniform(-1.0,1.0);
	double a, b, q;
	do {
		a = uniform(rng);
		b = uniform(rng);
		q = a*a+b*b;
	} while (q >= 1);
	double ranh = 2.0*std::sqrt(1-q);
	return Vec3{a*ranh, b*ranh, 1.0-2.0*q};
}

double centre_distance(int i) {
	return i*Size;
}


// Independent quintic transitions for size and well depth:
// S(y) = 6y^5 - 15y^4 + 10y^3 on [0,1], 0 below and 1 above (C2 at both ends).
double scaling(double s,double lo,double hi){
    double x=std::clamp((s-lo)/(hi-lo),0.0,1.0);
    return x*x*x*(10.0+x*(-15.0+6.0*x));
}
double potential(double r,double s,double Delta){
    double x=scaling(s,s_lo,s_hi);
    double k=k0+(1.0-k0)*x;
    double eps=Delta+(1.0-Delta)*scaling(s,z_lo,z_hi);
    double q6=std::pow(k/r,6);
    return 4.0*eps*q6*(q6-1.0);
}
// The radial points are independent, so they are shared out over threads.
// Each one samples with its own generator; the counts are statistically the
// same as with one global generator, but not the identical random stream.
void generate_histogram() {
	#pragma omp parallel for schedule(dynamic,1)
	for (int i=1; i<=Nr; i++) {
		std::seed_seq seed{42, i};
		std::mt19937 rng(seed);
		double r = centre_distance(i);
		for (int j=0; j<n_anchor_sample; j++) {
			// patch 1 at anchor*n1, patch 2 at (r,0,0) + anchor*n2
			Vec3 n1 = random_unit_vector(rng);
			Vec3 n2 = random_unit_vector(rng);
			double dx = anchor*n1.Bx - (anchor*n2.Bx + r);
			double dy = anchor*n1.By - anchor*n2.By;
			double dz = anchor*n1.Bz - anchor*n2.Bz;
			double s = std::sqrt(dx*dx+dy*dy+dz*dz);
			int Ibin = static_cast<int>(s*Isize);
			if (Ibin < Maxbin) Histogram[i][Ibin]++;
		}
        for(int b=0;b<Maxbin;b++) if(Histogram[i][b]>0) bins[i].emplace_back((b+0.5)*BinSize,std::log(double(Histogram[i][b])));
	}
}

struct JANAF {
	double T, lnKp, dH;
};

// NIST JANAF N-007 and N-032, formation energies in kJ/mol
std::vector<JANAF> janaf_table() {
	return {
		{250.0,  -1000.0*( 83.513-2.0*48.355)/(Rg*250.0),  9.732-2.0*33.460},
		{298.15, -1000.0*( 97.787-2.0*51.258)/(Rg*298.15), 9.079-2.0*33.095},
		{300.0,  -1000.0*( 98.338-2.0*51.371)/(Rg*300.0),  9.060-2.0*33.083},
		{350.0,  -1000.0*(113.251-2.0*54.445)/(Rg*350.0),  8.673-2.0*32.768},
		{400.0,  -1000.0*(128.204-2.0*57.560)/(Rg*400.0),  8.523-2.0*32.512},
		{450.0,  -1000.0*(143.163-2.0*60.703)/(Rg*450.0),  8.567-2.0*32.310},
		{500.0,  -1000.0*(158.109-2.0*63.867)/(Rg*500.0),  8.769-2.0*32.154}
	};
}


// Stable log of the orientational average, including all orientations.
double log_g(int i,double T,double Delta){
    double r=centre_distance(i);
    double Tstar=T/eps_kb;
    double largest=-std::numeric_limits<double>::infinity();
    double sum=0.0;
    for(const auto& bin:bins[i]){
        double x=bin.second-potential(r,bin.first,Delta)/Tstar;
        if(x>largest){
            sum=sum*std::exp(largest-x)+1.0;
            largest=x;
        }else sum+=std::exp(x-largest);
    }
    return largest+std::log(sum)-std::log(double(n_anchor_sample));
}
double lnkp_calculation(double T,double Delta,double Rb){
    double largest=-std::numeric_limits<double>::infinity();
    double sum=0.0;
    for(int i=1;i<=Nr;i++){
        double r=centre_distance(i);
        if(r>=Rb) break;
        double x=std::log(r*r*Size)+log_g(i,T,Delta);
        if(x>largest){
            sum=sum*std::exp(largest-x)+1.0;
            largest=x;
        }else sum+=std::exp(x-largest);
    }
    return std::log(2.0*M_PI*P0*std::pow(sigma,3)/(kb*T))+largest+std::log(sum);
}
double dh_calculation(double T,double Delta,double Rb){
    double h=0.1;
    return Rg*T*T*(lnkp_calculation(T+h,Delta,Rb)-lnkp_calculation(T-h,Delta,Rb))/(2.0*h*1000.0);
}
double mean_dimer_distance(double T,double Delta,double Rb){
    double largest=-std::numeric_limits<double>::infinity();
    double sum=0.0,weighted=0.0;
    for(int i=1;i<=Nr;i++){
        double r=centre_distance(i);
        if(r>=Rb) break;
        double x=std::log(r*r*Size)+log_g(i,T,Delta);
        if(x>largest){
            double f=std::exp(largest-x);
            sum=sum*f+1.0;
            weighted=weighted*f+r;
            largest=x;
        }else{
            double f=std::exp(x-largest);
            sum+=f;
            weighted+=r*f;
        }
    }
    return weighted/sum;
}
void write_pmf(double T,double Delta){
    std::ofstream out("radial_pmf.dat");
    out<<std::setprecision(12);
    out<<"# R/sigma g(R) F/epsilon F/(kBT) log(g)\n";
    for(int i=1;i<=Nr;i++){
        double lg=log_g(i,T,Delta);
        out<<centre_distance(i)<<' '<<std::exp(lg)<<' '<<-T/eps_kb*lg<<' '<<-lg<<' '<<lg<<'\n';
    }
}
using Params=std::array<double,3>;
struct Term{double U,logw;};
double objective(const Params& p,double Rb,const std::vector<JANAF>& data){
    if(!std::isfinite(p[0])||!std::isfinite(p[1])||!std::isfinite(p[2])||p[0]<=1||p[0]>100||p[1]<0||p[1]>=s_hi||p[2]<=p[1]+0.001||p[2]>2) return 1e100;
    s_lo=z_lo=p[1];
    z_hi=p[2];
    std::vector<Term> terms;
    for(int i=1;i<=Nr;i++){
        double r=centre_distance(i);
        if(r>=Rb) break;
        double w=std::log(r*r*Size/n_anchor_sample);
        for(const auto& b:bins[i]) terms.push_back({potential(r,b.first,p[0]),w+b.second});
    }
    auto lnK=[&](double T){
        double largest=-std::numeric_limits<double>::infinity(),sum=0;
        for(const auto& t:terms){
            double x=t.logw-t.U*eps_kb/T;
            if(x>largest){sum=sum*std::exp(largest-x)+1;largest=x;}
            else sum+=std::exp(x-largest);
        }
        return std::log(2.0*M_PI*P0*std::pow(sigma,3)/(kb*T))+largest+std::log(sum);
    };
    double E=0;
    for(const auto& row:data){
        double T=row.T;
        double eK=lnK(T)-row.lnKp;
        double dH=Rg*T*T*(lnK(T+0.1)-lnK(T-0.1))/200.0;
        double eH=1000*(dH-row.dH)/(Rg*T);
        E+=eK*eK+eH*eH;
    }
    return E/data.size();
}
struct Vertex{Params p;double E;};
Vertex optimise(Params start,double Rb,const std::vector<JANAF>& data){
    auto eval=[&](Params p){return Vertex{p,objective(p,Rb,data)};};
    std::array<Vertex,4> v;
    v[0]=eval(start);
    Params step={1.0,0.002,0.005};
    for(int j=0;j<3;j++){Params p=start;p[j]+=step[j];if(j==1) p[2]+=step[j];v[j+1]=eval(p);}
    auto sortv=[&](){std::sort(v.begin(),v.end(),[](const Vertex& a,const Vertex& b){return a.E<b.E;});};
    std::ofstream history("fit_error.dat");
    history<<"# iteration E Delta z_lo z_hi\n";
    for(int it=0;it<400;it++){
        sortv();
        history<<it<<' '<<v[0].E<<' '<<v[0].p[0]<<' '<<v[0].p[1]<<' '<<v[0].p[2]<<'\n';
        if(it%10==0) std::cout<<"Iteration "<<it<<" E="<<v[0].E<<std::endl;
        double spread=0;
        for(int j=1;j<4;j++) for(int k=0;k<3;k++) spread=std::max(spread,std::abs(v[j].p[k]-v[0].p[k]));
        if(spread<1e-6&&v[3].E-v[0].E<1e-8){std::cout<<"Simplex converged\n";return v[0];}
        Params c{};
        for(int k=0;k<3;k++) for(int j=0;j<3;j++) c[k]+=v[j].p[k]/3;
        auto point=[&](double f){Params p;for(int k=0;k<3;k++) p[k]=c[k]+f*(c[k]-v[3].p[k]);return eval(p);};
        Vertex r=point(1);
        if(r.E<v[0].E){Vertex e=point(2);v[3]=e.E<r.E?e:r;}
        else if(r.E<v[2].E) v[3]=r;
        else{
            bool outside=r.E<v[3].E;
            Vertex q=point(outside?0.5:-0.5);
            if(q.E<(outside?r.E:v[3].E)) v[3]=q;
            else for(int j=1;j<4;j++){Params p;for(int k=0;k<3;k++) p[k]=0.5*(v[0].p[k]+v[j].p[k]);v[j]=eval(p);}
        }
    }
    sortv();
    std::cout<<"Iteration limit reached; returning best point\n";
    return v[0];
}
int main(int argc,char** argv){
    // Usage: ./fit_radial [Delta/epsilon] [T in K] [Rb/sigma] [samples per R]
    double Delta=argc>1?std::atof(argv[1]):26.8057;
    double T=argc>2?std::atof(argv[2]):298.15;
    double Rb=argc>3?std::atof(argv[3]):0.70;
    if(argc>4) n_anchor_sample=std::atoi(argv[4]);
    if(!std::isfinite(Delta)||!std::isfinite(T)||!std::isfinite(Rb)||Delta<=0||T<=0||Rb<0||Rb>Nr*Size|| (Rb>0&&Rb<=Size)||n_anchor_sample<=0){
        std::cerr<<"Invalid parameters\n";
        return 1;
    }
    std::cout<<"Sampling "<<n_anchor_sample<<" pairs per radial point on "<<omp_get_max_threads()<<" threads..."<<std::endl;
    generate_histogram();
    if(Rb>0){
        Vertex best{};
        std::ofstream outer("geometry_fit.dat");
        outer<<"# iteration k0 mean_R_Angstrom E\n";
        for(int it=0;it<20;it++){
            best=optimise({Delta,z_lo,z_hi},Rb,janaf_table());
            Delta=best.p[0];s_lo=z_lo=best.p[1];z_hi=best.p[2];
            double distance=mean_dimer_distance(298.15,Delta,Rb)*sigma*1e10;
            outer<<it<<' '<<std::setprecision(12)<<k0<<' '<<distance<<' '<<best.E<<std::endl;
            std::cout<<"Geometry iteration "<<it<<" k0="<<k0<<" distance="<<distance<<std::endl;
            if(std::abs(distance-2.4136)<0.0005) break;
            if(it==19){std::cerr<<"Geometry tolerance not reached\n";break;}
            k0=std::clamp(k0+std::clamp((2.4136-distance)/(0.6*3.727),-0.02,0.02),0.50,0.70);
        }
        std::cout<<std::setprecision(12)<<"Delta="<<Delta<<" z_lo="<<z_lo<<" z_hi="<<z_hi<<" E="<<best.E<<'\n';
        std::ofstream params("fit_parameters.dat");
        params<<std::setprecision(12)<<"Delta "<<Delta<<"\ns_lo "<<s_lo<<"\ns_hi "<<s_hi<<"\nz_lo "<<z_lo<<"\nz_hi "<<z_hi<<"\nRb "<<Rb<<"\nanchor "<<anchor<<"\nk0 "<<k0<<"\nE "<<best.E<<'\n';
    }
    write_pmf(T,Delta);
    std::ofstream gp("plots.gp");
    gp<<"set terminal pngcairo size 1000,700\nset xlabel 'R/sigma'\nset xrange [0.45:2]\nset grid\nset output 'radial_pmf.png'\nset ylabel 'F/epsilon'\nset yrange [-40:20]\nplot 'radial_pmf.dat' u 1:3 w l lw 2 title 'Radial PMF'\nset output 'radial_pmf_full.png'\nset autoscale y\nplot 'radial_pmf.dat' u 1:($1>=0.60 && $1<=2 ? $3 : 1/0) w l lw 2 title 'Radial PMF'\nset yrange [1e-3:*]\nset output 'radial_g.png'\nset ylabel 'g(R)'\nset logscale y\nplot 'radial_pmf.dat' u 1:2 w l lw 2 title 'Orientational average'\n";
    if(Rb==0){
        std::cout<<"PMF written. Inspect the barrier before choosing Rb. No thermodynamic fit performed.\n";
        return 0;
    }
    std::ofstream out("Kp_fit.dat");
    out<<std::setprecision(12)<<"# T JANAF_lnK model_lnK JANAF_dH model_dH\n";
    std::ofstream geometry("dimer_distance.dat");
    geometry<<std::setprecision(12)<<"# T mean_R/sigma mean_R_Angstrom\n";
    double error=0.0, rmsK=0.0, rmsH=0.0;
    auto data=janaf_table();
    for(const auto& row:data){
        double lnK=lnkp_calculation(row.T,Delta,Rb);
        double dH=dh_calculation(row.T,Delta,Rb);
        double meanR=mean_dimer_distance(row.T,Delta,Rb);
        geometry<<row.T<<' '<<meanR<<' '<<meanR*sigma*1e10<<'\n';
        double eK=lnK-row.lnKp;
        double eH=1000.0*(dH-row.dH)/(Rg*row.T);
        error+=eK*eK+eH*eH;
        rmsK+=eK*eK; rmsH+=(dH-row.dH)*(dH-row.dH);
        out<<row.T<<' '<<row.lnKp<<' '<<lnK<<' '<<row.dH<<' '<<dH<<'\n';
    }
    std::cout<<"Mean dimer separation at "<<T<<" K: "<<mean_dimer_distance(T,Delta,Rb)*sigma*1e10<<" Angstrom\n";
    std::cout<<"RMS lnK: "<<std::sqrt(rmsK/data.size())<<"\nRMS dH (kJ/mol): "<<std::sqrt(rmsH/data.size())<<"\n";
    std::cout<<"Final objective: "<<error/data.size()<<"\n";
}

