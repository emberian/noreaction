/* Fourth-order Cartesian derivatives on the axisymmetric meridian.
   Lower radial ghosts are the exact pi-rotation of the opposite cells. */
#include <math.h>
#include <stddef.h>
#include <string.h>
#include "fields.h"

#define U(f) u[(size_t)(f)*size+n]
#define AT(f,di,dj) u[(size_t)(f)*size+n+(di)+(dj)*stride]
#define R(f) rhs[(size_t)(f)*size+n]
#define DX(f) ((AT(f,-2,0)-8*AT(f,-1,0)+8*AT(f,1,0)-AT(f,2,0))*d1)
#define DZ(f) ((AT(f,0,-2)-8*AT(f,0,-1)+8*AT(f,0,1)-AT(f,0,2))*d1)
#define DXX(f) ((-AT(f,-2,0)+16*AT(f,-1,0)-30*U(f)+16*AT(f,1,0)-AT(f,2,0))*d2)
#define DZZ(f) ((-AT(f,0,-2)+16*AT(f,0,-1)-30*U(f)+16*AT(f,0,1)-AT(f,0,2))*d2)
#define ROW(f,j) (AT(f,-2,j)-8*AT(f,-1,j)+8*AT(f,1,j)-AT(f,2,j))
#define DXZ(f) ((ROW(f,-2)-8*ROW(f,-1)+8*ROW(f,1)-ROW(f,2))*d1*d1)
#define KO(f,i,j) (AT(f,-3*i,-3*j)-6*AT(f,-2*i,-2*j)+15*AT(f,-i,-j)-20*U(f)+15*AT(f,i,j)-6*AT(f,2*i,2*j)+AT(f,3*i,3*j))

static int parity(int f) {
    return (f==F_vetU0 || f==F_betU0 || f==F_lambdaU0 ||
            f==F_hDD02 || f==F_aDD02) ? -1 : 1;
}

static void axis(double *u, int nr, int nz) {
    int stride=nr+3, size=stride*nz;
    #pragma omp parallel for collapse(2) schedule(static)
    for (int f=0; f<NF; f++) for (int j=0; j<nz; j++) {
        double *row=u+(size_t)f*size+j*stride+3;
        for (int k=0; k<3; k++) row[-1-k]=parity(f)*row[k];
    }
}

void evaluate(double *u, double *rhs, int nr, int nz, double h,
              double coupling, int shock, int measure) {
    axis(u,nr,nz);
    const int stride=nr+3, size=stride*nz;
    const double d1=1/(12*h), d2=d1/h;
    #pragma omp parallel for schedule(static)
    for (int j=0; j<nz; j++) for (int i=0; i<nr; i++) {
        const int n=j*stride+3+i;
        const double x=(i+0.5)*h, z=(j+0.5-0.5*nz)*h;
        if (i>=nr-3 || j<3 || j>=nz-3) {
            if (measure) {
                for (int f=0; f<ND; f++) R(f)=0;
                continue;
            }
            const double r=hypot(x,z);
            for (int f=0; f<NF; f++) {
                const double bg=(f==F_alpha || f==F_cf) ? 1.0 : 0.0;
                double dx=i>=nr-3 ? (3*U(f)-4*AT(f,-1,0)+AT(f,-2,0))/(2*h) : DX(f);
                double dz;
                if (j<3) dz=(-3*U(f)+4*AT(f,0,1)-AT(f,0,2))/(2*h);
                else if (j>=nz-3) dz=(3*U(f)-4*AT(f,0,-1)+AT(f,0,-2))/(2*h);
                else dz=DZ(f);
                double speed=f==F_alpha || f==F_trK ? M_SQRT2 : 1.0;
                R(f)=-speed*(x*dx+z*dz+U(f)-bg)/r;
            }
        } else if (measure) {
            #include "measure.inc"
        } else {
            #include "evolve.inc"
            for (int f=0; f<NF; f++) R(f)+=(0.12/(64*h))*(KO(f,1,0)+KO(f,0,1));
        }
    }
}

void project(double *u, int nr, int nz) {
    int stride=nr+3, size=stride*nz;
    #pragma omp parallel for schedule(static)
    for (int j=0; j<nz; j++) for (int i=0; i<nr; i++) {
        int n=j*stride+3+i;
        double xx=1+U(F_hDD00), yy=1+U(F_hDD11), zz=1+U(F_hDD22), xz=U(F_hDD02);
        double sub=xx*zz-xz*xz, scale=1/cbrt(sub*yy);
        double trace=(zz*U(F_aDD00)+xx*U(F_aDD22)-2*xz*U(F_aDD02))/sub+U(F_aDD11)/yy;
        U(F_hDD00)=xx*scale-1; U(F_hDD11)=yy*scale-1;
        U(F_hDD22)=zz*scale-1; U(F_hDD02)=xz*scale;
        U(F_aDD00)-=trace*xx/3; U(F_aDD11)-=trace*yy/3;
        U(F_aDD22)-=trace*zz/3; U(F_aDD02)-=trace*xz/3;
    }
}

/* All stages integrate the same coupled RHS; halo values are filled before use. */
void advance(double *u,double *stage,double *k,double *sum,int nr,int nz,
             double h,double dt,double coupling,int shock,int count) {
    size_t len=(size_t)NF*(nr+3)*nz;
    for (int iter=0; iter<count; iter++) {
        for (int a=0; a<4; a++) {
            evaluate(a==0 ? u : stage,k,nr,nz,h,coupling,shock,0);
            double weight=(a==0 || a==3) ? 1.0 : 2.0;
            #pragma omp parallel for schedule(static)
            for (size_t l=0; l<len; l++) {
                if (a==0) sum[l]=k[l];
                else sum[l]+=weight*k[l];
                if (a<3) stage[l]=u[l]+(a==2 ? dt : dt/2)*k[l];
                else u[l]+=dt*sum[l]/6;
            }
        }
        project(u,nr,nz);
    }
}
