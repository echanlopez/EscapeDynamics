/* section_orbit.c
 * Classifies one orbit started on the section with v and pu given (xi = -0.5) as vibrational or not,
 * from the maximal |v| of its returns. Companion of scripts/island_edge.py.
 * Build:  gcc -O3 -o section_orbit section_orbit.c -lm
 * Usage:  section_orbit kappa g v pu smax ds
 * License: MIT */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double xi=-.5,K,g2;
static void F(double u,double v,double*a,double*b){double Q=u*u+v*v,z=.5*(u*u-v*v),r=u*v,h=z+2,q=1/(z+1),R=sqrt(r*r+h*h),D=R*R+h*R;
 double G=-xi+K/R-.25*K*q+.5*g2*r*r/D/D,Gr=-K*r/R/R/R+g2*(r/D/D-r*r*(2*r+h*r/R)/D/D/D),Gz=-K*h/R/R/R+.25*K*q*q-g2*r*r*(2*h+R+h*h/R)/D/D/D;
 *a=-(2*u*G+Q*(Gr*v+Gz*u));*b=-(2*v*G+Q*(Gr*u-Gz*v));}
int main(int c,char**a){K=atof(a[1]);double g=atof(a[2]);g2=g*g;double v=atof(a[3]),pu=atof(a[4]),smax=atof(a[5]),ds=atof(a[6]);
 double z=-v*v/2,q2=4-pu*pu-2*v*v*(-xi+K/(z+2)-.25*K/(z+1));if(q2<-1e-9){printf("not allowed %g\n",q2);return 0;}
 double y[4]={0,v,pu,-sqrt(q2>0?q2:0)};
 const double X=0.1786178958448091,La=-0.2123418310626054,H=-0.06626458266981849,dr[5]={X,H,1-2*(H+X),H,X},ki[5]={(1-2*La)/2,La,La,(1-2*La)/2,0};
 long n=smax/ds;double mv=0,mp=0,th=0,tmin=0,tmax=0,mz=1;
 for(long j=1;j<=n;j++){double u0=y[0],v0=y[1];for(int m=0;m<5;m++){y[0]+=dr[m]*ds*y[2];y[1]+=dr[m]*ds*y[3];if(m<4){double A,B;F(y[0],y[1],&A,&B);y[2]+=ki[m]*ds*A;y[3]+=ki[m]*ds*B;}}
  th+=atan2(u0*y[1]-v0*y[0],u0*y[0]+v0*y[1])/M_PI;if(th<tmin)tmin=th;if(th>tmax)tmax=th;double zz=.5*(y[0]*y[0]-y[1]*y[1]);if(zz<mz)mz=zz;
  if(u0<0&&y[0]>=0){if(fabs(y[1])>mv)mv=fabs(y[1]);if(fabs(y[3])>mp)mp=fabs(y[3]);}
  if(zz<-.9){printf("K=%.3f g=%.4f v=%g ESCAPES s=%.0f\n",K,g,v,j*ds);return 0;}}
 printf("K=%.3f g=%.4f v=%g pv0=%.4f max|v|=%.3f max|pv|=%.3f zmin=%.3f turns range [%.1f,%.1f] %s\n",K,g,v,-sqrt(q2>0?q2:0),mv,mp,mz,tmin,tmax,(tmax-tmin)<1.5?"VIBRATIONAL":"ROTATES");}
