#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include <stdbool.h>

//2D Ising model with Wolff (cluster), via non-iterative (complete) energy and magnetization.
//Adds new sites through Boolean matrix checks

void init_ret(int L,int ret[L][L]){  // inizializzazione del reticolo con tutti spin +1
    int i,j;
    for(i=0;i<L;i++){
        for(j=0;j<L;j++){
            ret[i][j]=1;
        }
    }
}

void reset_cluster_bool(int L, bool in_cluster[L][L], int *cls_xval, int *cls_yval, int cluster_size){
    for(int i = 0; i < cluster_size; i++){
        in_cluster[cls_xval[i]][cls_yval[i]] = false; //svuota la matrice in_cluster
    }
}

int build_cluster(int L, int L2, int ret[L][L], int cls_xval[L2], int cls_yval[L2], bool in_cluster[L][L], double beta) {
    int i = 1, j, d;
    int x, y, xt, yt;
    int newsize = 1, oldsize = 0;
    double P = 1 - exp(-2 * beta);

    // vettori per i vicini: destra, sinistra, sotto, sopra
    int dx[4] = {0, 0, 1, -1};
    int dy[4] = {1, -1, 0, 0};

    // punto di partenza casuale
    cls_xval[0] = rand() % L;
    cls_yval[0] = rand() % L;
    in_cluster[cls_xval[0]][cls_yval[0]] = true;

    while(newsize > oldsize) {
        for(j = oldsize; j < newsize; j++) {
            xt = cls_xval[j];   //coordinate del sito aggiunto
            yt = cls_yval[j];

            for(d = 0; d < 4; d++) {
                x = (xt + dx[d] + L) % L;  // controllo vicini (down up right left)
                y = (yt + dy[d] + L) % L;

                if(ret[x][y] == ret[xt][yt] && !in_cluster[x][y]) { //spin uguale e in_cluster=false
                    double w = (double)rand() / RAND_MAX;
                    if(w < P) {
                        cls_xval[i] = x;
                        cls_yval[i] = y;
                        in_cluster[x][y] = true;
                        i++;
                    }
                }
            }
        }
        oldsize = newsize;
        newsize = i;
    }   //se non aggiunge niente, si ferma

    return newsize;  // ritorna la dimensione finale del cluster
}

void flip_cluster(int L,int L2,int ret[L][L],int cls_xval[L2],int cls_yval[L2],int cluster_size){
    int i;
    for(i=0;i<cluster_size;i++){    //scorre i siti del cluster salvati nell'array e flippa
        ret[cls_xval[i]][cls_yval[i]]*=-1;
    }
}

double energia(int L,int ret[L][L]){  // calcolo energia della configurazione
int i,j;
double sum=0.0;
for(i=0;i<L;i++){
    for(j=0;j<L;j++){
        sum+=-ret[i][j]*ret[(i+1)%L][j]; //sotto con condizioni periodiche
        sum+=-ret[i][j]*ret[i][(j+1)%L]; //destra con condizioni periodiche
        }
}
return (double)sum/(double)(L*L);
}

double magnetizzazione(int L,int ret[L][L]){  // calcolo magnetizzazione della configurazione
int i,j,mag=0;
for(i=0;i<L;i++){
    for(j=0;j<L;j++){
        mag+=ret[i][j];
    }
}
return (double)mag/(double)(L*L);
}


int main(int argc,char *argv[]){
//------------------------INIZIALIZZAZIONE DEL PROGRAMMA
srand(time(NULL));
//srand(2647991);

if (argc < 5) {
        printf("Troppi pochi argomenti\n", argv[0]);
        return 1;
    }
// ordine inserimento parametri
int L=atoi(argv[1]);    //dimensione del reticolo LxL
int n=atoi(argv[2]);    // numero di iterazioni per ciclo
int cicli=atoi(argv[3]);    // numero di cicli
double beta=strtod(argv[4],NULL);   // beta=1/(kT) temperatura
int L2=L*L;

// matrice booleana per sapere se un sito è già nel cluster
bool in_cluster[L][L];  //matrice di appartenenza al cluster
for(int ix = 0; ix < L; ix++){
    for(int iy = 0; iy < L; iy++){
        in_cluster[ix][iy] = false; //inizializzo a cluster nullo
    }
}

int i,j,cluster_size;
double mag,en;
char filename[100];

time_t start_time=time(NULL);

// inizializzazione reticolo
int ret[L][L];
init_ret(L,ret);

int cls_xval[L2],cls_yval[L2];  // vettori che contengono le coordinate x e y dei siti appartenenti al cluster

sprintf(filename, "b%.6lf_L%d_n%d_opt.dat",beta,L,n); 

// calcolo magnetizzazione e energia
FILE *fp;
fp=fopen(filename,"w");

for(i=0;i<cicli;i++){  // cicli
    for(j=0;j<n;j++){// iterazioni nel singolo ciclo
        cluster_size=build_cluster(L,L2,ret,cls_xval,cls_yval,in_cluster, beta);  // creo il cluster
        flip_cluster(L,L2,ret,cls_xval,cls_yval,cluster_size);  // flippo il cluster
        if (j!=(n-1)) reset_cluster_bool(L, in_cluster, cls_xval, cls_yval, cluster_size);
        //resets cluster in case of multiple sub-routines per cycle
    }
    mag=magnetizzazione(L,ret);
    en=energia(L,ret);
    fprintf(fp,"%lf %lf\n",mag,en);
    reset_cluster_bool(L, in_cluster, cls_xval, cls_yval, cluster_size);
}

fclose(fp);


time_t end_time=time(NULL);
time_t diff = end_time - start_time;

int hours = diff / 3600;
int minutes = (diff % 3600) / 60;
int seconds = diff % 60;

printf("%s done! Elapsed time: %d h %d min %d sec\n", filename, hours, minutes, seconds);
return 0;
}

/*OPZIONE CALCOLO ENERIGA ITERATIVA

double energia(double previous_en, int L,int L2, int ret[L][L], bool in_cluster[L][L], cluster_type cluster){  // calcolo energia della configurazione
    int i, d;
    double dE=0;
    int xt, yt, x, y;        //variabili ausiliarie allo spostamento
    int dx[4] = {0, 0, 1, -1};  //definisco le direzioni di controllo
    int dy[4] = {1, -1, 0, 0};

    for (i=0; i<cluster.size; i++){     //scorro il cluster
        xt=cluster.xval[i];         //coordinata dell'i-esimo sito del cluster
        yt=cluster.yval[i];
        for(d = 0; d < 4; d++) {
            x = (xt + dx[d] + L) % L;  // controllo vicini (down up right left)
            y = (yt + dy[d] + L) % L;

            if(!in_cluster[x][y]) { //calcolo energia tra sito del cluster e siti ESCLUSI 
                dE -= (ret[x][y])*(ret[xt][yt]);
            }
        }
    }
    double new_en=previous_en + (2*(double)dE/(double)L2);
    return new_en;
}
    

ISSUE: still pretty slow for very large lattices
    SOLUTION: may use fwrite() function and later fread for analysis*/

