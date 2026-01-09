/* Este programa tiene como objetivo simular la creación de los sistema solares desde numerosos planetesimales, viendo cuantos planetas quedan y como 
la energía evoluciona; tratando la colision de los planetesimales como perfectamente inelásticas*/


#include <stdio.h>
#include <math.h>
#include <iostream>
#include <cmath>
#include <stdlib.h>
#include <time.h>

// Este programa va a simular el movimiento del Sistema solar 
// Teniendo solo en cuenta la interacción entre el Sol y cada planetesimal

#define G 6.67430e-11
#define UA 1.496e11
#define Ms 1.98e30
#define PI 3.14159265359
#define N 200
#define H 0.0007
//#define Densroc 3.7606838e-16
//#define Densgas 9.2136756e-17


double V[N], X[N+1],Y[N+1],AX[N+1],AY[N+1],T[N+1],M[N+1],VX[N+1],VY[N+1],E[N+1],R[N+1];
double ro[N+1], D[N+1], distcuerpos[N+1][N+1];
int chocado, NMENOSCHOQUE, choqterr, choqugas,repet;

//[0]-> Sol



double Conv_tempo_desde_SI(double t);
//double Conv_dist_a_UA(double r);
double Conv_vel_desde_SI(double v);
//double Dist_a_0(double x,double y);
void Distij();
void Acel(double A[N+1][2]);
void Pos(double X[N+1], double Y[N+1], double A[N+1][2]);
void Vel(double A[N+1][2]);
void Colision(int i, int j);
bool Sionochocaconsol(int i, int j);
bool Sionochocarterres(int i, int j);
bool Sionochocagas(int i, int j);


using namespace std;

int main()
{
                double A[N+1][2],Periodo[N+1], e[N+1], a[N+1];
                int i,j,k;
                int remanente, expulsado;
                FILE *f, *f1;
                f=fopen("planets_data1.dat","w");
                f1=fopen("datosplanetas.txt","w");

                srand(time(NULL));




for(repet=0; repet<100; repet++){

                for(i=0;i<=N;i++){
                A[i][0]=0;
                A[i][1]=0;
                }


///////////////////////////////////////////////////////////////////////////////////////////////////////////CONDICIONES INICIALES
/////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////Introducción de las MASAS

M[0]=1;
for(i=1;i<=N/10;i++) 
{
    //M[i]=5e-6;
     M[i]= 1.613065e-7;
}
for(i=N/10+1;i<=N;i++) 
{
    M[i]= 7.45226e-6;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////CONDICIONES INICIALES
/////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////Introducción de los radios 
//TODOS LOS CUERPOS CON LA MISMA DENSIDAD
for(i=0;i<=N; i++)
{
R[i]=cbrt(3.0/4.0/PI*M[i]/(1225)*Ms)/UA;
}

/*
R[0]=cbrt(3.0/4.0/PI*M[0]/(1225)*Ms)*Conv_dist_a_UA(1);
*/
// Densidad de planetas rocosos media del SS=5000kg/m³ = 3.7606838e-16 Ms/UA
/*for(i=1;i<=N/10; i++)
{
R[i]=cbrt(3.0/4.0/PI*M[i]/(5000)*Ms)*Conv_dist_a_UA(1);
}

// Densidad de planetas gaseosos media del SS=1225kg/m³ = 9.2136756e-17 Ms/UA
for(i=N/10+1;i<=N; i++)
{
R[i]=cbrt(3.0/4.0/PI*M[i]/(1225)*Ms)*Conv_dist_a_UA(1);
}*/

/*for(i=0; i<=N; i++)
{
    cout << R[i];
    cout << "\n";
}*/


/////////////////////////////////////////////////////////////////////////////////////////////
// 


for(i=1;i<=N;i++){
    ro[i]= (rand () % 1000000)/1000000.0*2.0*PI;
}








X[0]=0;
Y[0]=0;


for(i=1;i<=N/10;i++) 
{   
//    D[i]=(rand () % 3500000 +300000)/1000000.0;  
//VOY A PONER FINALMENTE EL LIMITE MÁS ALLÁ DE LA POSICION DE MERCURIO POR
//LOS PROBLEMAS COMPUTACIONALES QUE CONLLEVA 
D[i]=(rand () % 2000000 +600000)/1000000.0;  
}
for(i=N/10+1;i<=N;i++) 
{   
    D[i]=(rand () % 250000000 +30000000)/10000000.0;   
}

for(i=1;i<=N;i++){
    X[i]= cos(ro[i])*D[i];
    Y[i]= sin(ro[i])*D[i];
}


/////////////////////////////////////////////////////////////////////////////////
///////////////////EXCENTRICIDAD//////////////

for(i=1;i<=N;i++) 
{   
    e[i]=(rand () % 2500000 )/10000000.0;   
}

// SEMIEJE MAYOR
    for(i=1;i<=N;i++) 
{   
    a[i]=D[i]/(1-e[i]); 
}


//////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////
// Ahora añado la velocidad inicial de los cuerpos, estando el Sol quieto y el resto de los 
// Planetesimales a una velocidad aleatoria dentro de un intervalo adecuado, teniendo en cuenta en qué unidades estamos trabajando

V[0]=0;
VX[0]=0;
VY[0]=0;

//for(i=1;i<=N/10;i++){
//VX[i]= 0; VY[i]=0;
//V[i]= sqrt(G*Ms*(2.0/D[i]-1.0/a[i])/UA)*Conv_vel_desde_SI(1);
//V[i]= (rand () % 900000 +800000)*sqrt(G*Ms/D[i]/UA)*Conv_vel_desde_SI(1)/1000000;
//V[i]= (rand () % 4600 +4550)*sqrt(2*G*Ms/Dist_a_0(X[i],Y[i])*Conv_dist_a_UA(1))*Conv_vel_desde_SI(1)/10000;
//}
for(i=1;i<=N;i++){
//VX[i]= 0; VY[i]=0;
V[i]= Conv_vel_desde_SI(sqrt(G*Ms*(2.0/D[i]-1.0/a[i])/UA)*1);
//V[i]= (rand () % 900000 +800000)*sqrt(G*Ms/D[i]/UA)*Conv_vel_desde_SI(1)/1000000;
//V[i]= (rand () % 4550 +4550)*sqrt(2*G*Ms/Dist_a_0(X[i],Y[i])*Conv_dist_a_UA(1))*Conv_vel_desde_SI(1)/10000;
}

for(i=1;i<=N;i++){
    VX[i]= -sin(ro[i])*V[i];
    VY[i]= cos(ro[i])*V[i];
}


//////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////// FIN DE CONDICIONES INICIALES

///////////////////////////////Pocedo a hacer el CALCULO DE A(t=0)


Acel(A);

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//Ahora pongo a avanzar el tiempo
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


    chocado=0;
    choqterr=0;
    //choqugas=0;
    NMENOSCHOQUE = N;


    for(k=0;k<10000000;k++){



        Pos(X,Y,A);

        Distij();
        //Comprobamos si choca con el sol
        for(j=1;j<=N/10-choqterr;j++){
        if(Sionochocaconsol(0,j)==true){
            Colision(0,j);
            choqterr++;
            chocado++;
            //cout << chocado; cout << "; ";
            //cout << 0; cout << "; "; cout << j;
            //cout << "; "; cout << k; cout << " \n"; 
            NMENOSCHOQUE = N - chocado;
            }
        }  


    
        for(i=1;i<=N/10-choqterr;i++){
        for(j=i+1;j<=N/10-choqterr;j++){
        if(Sionochocarterres(i,j)==true){
            Colision(i,j);
            chocado++;
            choqterr++;
            //cout << chocado; cout << "; ";
            //cout << i; cout << "; "; cout << j;
            //cout << "; "; cout << k; cout << " \n"; 
            NMENOSCHOQUE = N - chocado;
            }
        }
        }  

        for(i=N/10-choqterr+1;i<=NMENOSCHOQUE;i++){
        for(j=i+1;j<=NMENOSCHOQUE;j++){
        if(Sionochocagas(i,j)==true){
            Colision(i,j);
            chocado++;
            //choqugas++;
            //cout << chocado; cout << "; ";
            //cout << i; cout << "; "; cout << j;
            //cout << "; "; cout << k; cout << " \n"; 
            NMENOSCHOQUE = N - chocado;
            }
        }
        }  


        /*    if(k%1000==0){
        for(i=0;i<=NMENOSCHOQUE;i++){
        fprintf(f,"%lf, %lf%s",X[i], Y[i],"\n");
        }
        //fprintf(f,"\n");

        for(i=NMENOSCHOQUE;i<=N;i++){
        fprintf(f,"%i, %i%s",0, 0,"\n");
        }
        fprintf(f,"\n");

        } */


        //Voy a guardar los datos de la aceleración en t con los auxiliares AX y AY para luego usarlos en la determinación de la velocidad
        for(i=1;i<=NMENOSCHOQUE;i++){
            AX[i]=A[i][0];
            AY[i]=A[i][1];
        }
        Acel(A);

        Vel(A);

      //  if(M[i]==0)

    }


//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
Distij();
/*remanente=0;
expulsado=0;
for(i=1;i<=NMENOSCHOQUE;i++){
        if(distcuerpos[i][0]<100) { remanente++;
    } else { expulsado++;}
}

cout << remanente; cout << "permanecen";
cout << expulsado; cout << "salen proyectados fuera del sistema"; */

for(i=1;i<=NMENOSCHOQUE;i++){
    V[i]=sqrt(VX[i]*VX[i]+VY[i]*VY[i]);
}


for(i=1;i<=NMENOSCHOQUE;i++){
        /*cout << i; cout << "; "; cout << M[i]; cout << "; ";
        cout << distcuerpos[i][0]; cout << "; "; 
        a[i]=distcuerpos[i][0]/(2.0-distcuerpos[i][0]*V[i]*V[i]);
        cout << a[i]; cout << "; ";
        cout << 2*PI*sqrt(a[i]*a[i]*a[i])/Conv_tempo_desde_SI(1)/3600/24/365.25; cout << "; ";  
        cout << e[i]; cout << "; ";
        cout << 1.0/2.0*M[i]*Ms*V[i]*V[i]/Conv_vel_desde_SI(1)/Conv_vel_desde_SI(1)-G*Ms*M[i]*Ms/distcuerpos[i][0]; cout << "\n"; 
        */
        a[i]=distcuerpos[i][0]/(2.0-distcuerpos[i][0]*V[i]*V[i]);
        T[i]=2*PI*sqrt(a[i]*a[i]*a[i])/Conv_tempo_desde_SI(1)/3600/24/365.25;
        E[i]=1.0/2.0*M[i]*Ms*V[i]*V[i]/Conv_vel_desde_SI(1)/Conv_vel_desde_SI(1)-G*Ms*M[0]*M[i]*Ms/distcuerpos[i][0]/UA;
        e[i]=sqrt(1.0+2.0*E[i]*distcuerpos[i][0]*UA*distcuerpos[i][0]*UA*V[i]*V[i]/Conv_vel_desde_SI(1)/Conv_vel_desde_SI(1)/G/M[0]/M[0]/Ms/G/Ms/M[i]/Ms);
        fprintf(f1,"%lf%s%lf%s%lf%s%lf%s%lf%s",(M[i]*Ms),"\t" , a[i], "\t" ,T[i], "\t" ,E[i], "\t" ,e[i],"\n");
        


}
        fprintf(f1, "\n");

}

fclose(f);
fclose(f1);

 return 0;
}





//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////FUNCIONES////////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

//Tener en cuenta que las distancias iniciales ya están en UA, se puede usar la inversa para volver a pasar a metros

double Conv_tempo_desde_SI(double t){
    t=sqrt((G*Ms/UA/UA/UA))*t;
    return t;
}

double Conv_vel_desde_SI(double v){
    v=1/UA/Conv_tempo_desde_SI(1)*v;
    return v;
}

void Distij(){
    double dist;
    int l,m;
    for(l=0;l<=NMENOSCHOQUE;l++){
        for(m=0;m<=NMENOSCHOQUE;m++){
    distcuerpos[l][m]=sqrt((X[l]-X[m])*(X[l]-X[m])+(Y[l]-Y[m])*(Y[l]-Y[m]));
        }}
}



void Acel(double A[N+1][2]){
    double theta;
    int i,j;
     Distij();
for(i=1;i<=(NMENOSCHOQUE);i++)
{
    // Quito los factores de sum ya que no hay que aplicación de la linealidad al considerar que los planetesimales no interactuan entre sí.
//    sum[0]=0;
//    sum[1]=0;
    //Cambio el ciclo for que habia en el anterior programa a que solo interaccionen con el cuerpo 0 (el sol)
    j=0;
            if((X[i]-X[j])!=0){
            theta=atan((Y[i]-Y[j])/(X[i]-X[j]));
                if(((X[i]-X[j])<0)){
                    theta=theta+PI;
                }
            } else {
                theta=PI/2*(Y[i]-Y[j])/fabs(Y[i]-Y[j]); }//Signo de Yi-Yj, para que tenga en cuenta la posición
            //En dirección x
            if ((X[i]-X[j])!=0){
            A[i][0]=-1.0*M[j]*(fabs(distcuerpos[i][j]))/fabs(pow(distcuerpos[i][j],3))*cos(theta); //*(X[i]-X[j])/abs(X[i]-X[j]);
            }
            //En dirección y
            if ((Y[i]-Y[j])!=0){
            A[i][1]=-1.0*M[j]*(fabs(distcuerpos[i][j]))/fabs(pow(distcuerpos[i][j],3))*sin(theta); //*(Y[i]-Y[j])/abs(Y[i]-Y[j]);
            }
        
}
    return;
    }

void Pos(double X[N+1], double Y[N+1], double A[N+1][2]){
        int i;
        for(i=1;i<=(NMENOSCHOQUE);i++){

        X[i]=X[i]+VX[i]*H+1/2*AX[i]*H*H;
        Y[i]=Y[i]+VY[i]*H+1/2*AY[i]*H*H;
    } 
    return;
}

void Vel(double A[N+1][2]){
    int i;
    
    for(i=1;i<=(NMENOSCHOQUE);i++){
        VX[i]=VX[i]+H/2*AX[i]+H/2*A[i][0];
        VY[i]=VY[i]+H/2*AY[i]+H/2*A[i][1];
    }
    return;
}
/*
void Energia(){
    int i,j;
    for(i=1;i<=(NMENOSCHOQUE);i++){
    E[i]= VX[i]*VX[i]*M[i]/2+ VY[i]* VY[i]*M[i]/2;
    for(j=1;j<=N;j++){
        if(j!=i){
        E[i]=E[i]-M[i]*M[j]/distcuerpos[i][j];
        }
    }
    }
}*/

void Colision(int i, int j){
double aux;

    if(i<=N/10-choqterr){
        
        if(i<j){
    VX[i]=(M[i]*VX[i]+M[j]*VX[j])/(M[i]+M[j]);
    VY[i]=(M[i]*VY[i]+M[j]*VY[j])/(M[i]+M[j]);

    R[i]=R[i]*cbrt((M[i]+M[j])/M[i]);

    M[i]=M[i]+M[j];

    X[j]=X[N/10-choqterr];
    Y[j]=Y[N/10-choqterr];

    VX[j]=VX[N/10-choqterr];
    VY[j]=VY[N/10-choqterr];

    R[j]=R[N/10-choqterr];

    M[j]=M[N/10-choqterr];


    X[N/10-choqterr]=X[NMENOSCHOQUE];
    Y[N/10-choqterr]=Y[NMENOSCHOQUE];

    VX[N/10-choqterr]=VX[NMENOSCHOQUE];
    VY[N/10-choqterr]=VY[NMENOSCHOQUE];

    R[N/10-choqterr]=R[NMENOSCHOQUE];

    M[N/10-choqterr]=M[NMENOSCHOQUE];


    X[NMENOSCHOQUE]=0;
    Y[NMENOSCHOQUE]=0;

    VX[NMENOSCHOQUE]=0;
    VY[NMENOSCHOQUE]=0;

    R[NMENOSCHOQUE]=0;

    M[NMENOSCHOQUE]=0;


    } else {
        VX[j]=(M[i]*VX[i]+M[j]*VX[j])/(M[i]+M[j]);
        VY[j]=(M[i]*VY[i]+M[j]*VY[j])/(M[i]+M[j]);

        R[j]=R[i]*cbrt((M[i]+M[j])/M[i]);

        M[j]=M[i]+M[j];

        X[i]=X[N/10-choqterr];
        Y[i]=Y[N/10-choqterr];

        VX[i]=VX[N/10-choqterr];
        VY[i]=VY[N/10-choqterr];

        R[i]=R[N/10-choqterr];

        M[i]=M[N/10-choqterr];


        X[N/10-choqterr]=X[NMENOSCHOQUE];
        Y[N/10-choqterr]=Y[NMENOSCHOQUE];

        VX[N/10-choqterr]=VX[NMENOSCHOQUE];
        VY[N/10-choqterr]=VY[NMENOSCHOQUE];

        R[N/10-choqterr]=R[NMENOSCHOQUE];

        M[N/10-choqterr]=M[NMENOSCHOQUE];


        X[NMENOSCHOQUE]=0;
        Y[NMENOSCHOQUE]=0;

        VX[NMENOSCHOQUE]=0;
        VY[NMENOSCHOQUE]=0;

        R[NMENOSCHOQUE]=0;

        M[NMENOSCHOQUE]=0;


        }


        } else {    if(i<j){
        VX[i]=(M[i]*VX[i]+M[j]*VX[j])/(M[i]+M[j]);
        VY[i]=(M[i]*VY[i]+M[j]*VY[j])/(M[i]+M[j]);

        R[i]=R[i]*cbrt((M[i]+M[j])/M[i]);

        M[i]=M[i]+M[j];

        X[j]=X[NMENOSCHOQUE];
        Y[j]=Y[NMENOSCHOQUE];

        VX[j]=VX[NMENOSCHOQUE];
        VY[j]=VY[NMENOSCHOQUE];

        R[j]=R[NMENOSCHOQUE];

        M[j]=M[NMENOSCHOQUE];

        X[NMENOSCHOQUE]=0;
        Y[NMENOSCHOQUE]=0;

        VX[NMENOSCHOQUE]=0;
        VY[NMENOSCHOQUE]=0;

        R[NMENOSCHOQUE]=0;

        M[NMENOSCHOQUE]=0;


    } else {
        VX[j]=(M[i]*VX[i]+M[j]*VX[j])/(M[i]+M[j]);
        VY[j]=(M[i]*VY[i]+M[j]*VY[j])/(M[i]+M[j]);

        R[j]=R[i]*cbrt((M[i]+M[j])/M[i]);

        M[j]=M[i]+M[j];

        X[i]=X[NMENOSCHOQUE];
        Y[i]=Y[NMENOSCHOQUE];


        VX[i]=VX[NMENOSCHOQUE];
        VY[i]=VY[NMENOSCHOQUE];

        R[i]=R[NMENOSCHOQUE];

        M[i]=M[NMENOSCHOQUE];

        X[NMENOSCHOQUE]=0;
        Y[NMENOSCHOQUE]=0;

        VX[NMENOSCHOQUE]=0;
        VY[NMENOSCHOQUE]=0;

        R[NMENOSCHOQUE]=0;

        M[NMENOSCHOQUE]=0;



    }

    }
}

bool Sionochocaconsol(int i, int j){
    bool siono;
    if(distcuerpos[i][j]<=(40*(R[i]+R[j]))){
        siono=true;
    } else {siono=false;}

    return siono;
}

bool Sionochocarterres(int i, int j){
    bool siono;
    if(distcuerpos[i][j]<=(1000*(R[i]+R[j]))){
        siono=true;
    } else {siono=false;}

    return siono;
}

bool Sionochocagas(int i, int j){
    bool siono;
    if(distcuerpos[i][j]<=(4500*(R[i]+R[j]))){
        siono=true;
    } else {siono=false;}

    return siono;
}