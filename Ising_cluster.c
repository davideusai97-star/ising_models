#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include <stdbool.h>

void init_ret(int L,int ret[L][L]){  // inizializzazione del reticolo con tutti spin +1
int i,j;
for(i=0;i<L;i++){
    for(j=0;j<L;j++){
        ret[i][j]=1;
    }
}
}

bool check_ret(int L2,int cls_xval[L2],int cls_yval[L2],int x,int y,int cluster_size){ // count prende il numero di elementi aggiunti ai vettori xval e yval, che coincide con i in build_cluster
int i;
for(i=0;i<cluster_size;i++){
    if(x==cls_xval[i] && y==cls_yval[i])
        return true;  // il sito in analisi è già presente nel cluster
}
return false; // il sito non è presente nel cluster
}

int build_cluster(int L,int L2,int ret[L][L],int cls_xval[L2],int cls_yval[L2],double beta){
int i=1,j;
int d,x,y,xt,yt;
int newsize=1,oldsize=0;
double P=1-exp(-2*beta);  //probabilità di accettazione
double w;   // peso di accettazione per l'aggiunta di un nuovo sito al cluster
int dx[4]={0,0,1,-1};   // vettori per scorrere i primi vicini a destra,sinistra
int dy[4]={1,-1,0,0};   // vettori per scorrere i primi vicini sopra,sotto
cls_xval[0]=rand()%L;  // punto di inizio del cluster random
cls_yval[0]=rand()%L;

while(newsize>oldsize){ // controlla che sia stato effettivamente aggiunto un sito al cluster
    for(j=oldsize;j<newsize;j++){  // check su tutti i siti aggiunti al ciclo precedente
        xt=cls_xval[j]; // coordinate del sito in analisi
        yt=cls_yval[j];
        for(d=0;d<4;d++){  //0-sotto,1-sopra,2-destra,3-sinistra
            x=(xt+dx[d]+L)%L;   //aggiungere L previene il fare il modulo su -1%L negativo
            y=(yt+dy[d]+L)%L;   // rendendolo (L-1)%L, corretto 
            if(ret[x][y]==ret[xt][yt] && check_ret(L2,cls_xval,cls_yval,x,y,i)==false){  // stesso spin e non è già nel cluster
                w=(double)rand()/(double)RAND_MAX;  //w in [0,1]
                if(w<P){
                    cls_xval[i]=x;  //aggiungiamo il nuovo sito al cluster con probabilità P
                    cls_yval[i]=y;
                    i++;
                }
            }
        }
    }
    oldsize=newsize;
    newsize=i;
}
return newsize;
}

void flip_cluster(int L,int L2,int ret[L][L],int cls_xval[L2],int cls_yval[L2],int cluster_size){ // guarda le coordinate dei siti appartenenti al cluster (salvate in xval e yval) e flippa i rispettivi spin
int i,j;
for(i=0;i<cluster_size;i++){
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
if (argc < 5) {
        printf("Troppi pochi argomenti\n", argv[0]);
        return 1;
    }
// ordine inserimento parametri
int L=atoi(argv[1]);    //dimensione del reticolo LxL
int n=atoi(argv[2]);    // numero di iterazioni per ciclo
int cicli=atoi(argv[3]);    // numero di cicli
double beta=strtod(argv[4],NULL);   // beta=1/(kT) temperatura


int i,j,cluster_size;
double mag,en;
char filename[100];

time_t start_time=time(NULL);

// inizializzazione reticolo
int ret[L][L];
init_ret(L,ret);

int L2=L*L;
int cls_xval[L2],cls_yval[L2];  // vettori che contengono le coordinate x e y dei siti appartenenti al cluster

sprintf(filename, "b%.6lf_L%d.dat",beta,L); 

// calcolo magnetizzazione e energia
FILE *fp;
fp=fopen(filename,"w");

for(i=0;i<cicli;i++){  // cicli
    for(j=0;j<n;j++) { // iterazioni nel singolo ciclo
        cluster_size=build_cluster(L,L2,ret,cls_xval,cls_yval,beta);  // creo il cluster
        flip_cluster(L,L2,ret,cls_xval,cls_yval,cluster_size);  // flippo il cluster
    }
    mag=magnetizzazione(L,ret);
    en=energia(L,ret);
    fprintf(fp,"%lf %lf\n",mag,en);
}

fclose(fp);

time_t end_time=time(NULL);
time_t diff = end_time - start_time;

int hours = diff / 3600;
int minutes = (diff % 3600) / 60;
int seconds = diff % 60;

printf("Elapsed time: %d h %d min %d sec\n", hours, minutes, seconds);

return 0;
}