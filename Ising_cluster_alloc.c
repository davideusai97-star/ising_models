#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include <stdbool.h>

//2D Ising model with Wolff (cluster), via non-iterative (complete) energy and magnetization.
//Define a structure "cluster" with size and dynamic allocated coordinates.
//Adds new sites through Boolean matrix checks

typedef struct {
    int size;
    int* xval;
    int* yval;
} cluster_type;

void init_ret(int L,int ret[L][L]){  // inizializzazione del reticolo con tutti spin +1
    int i,j;
    for(i=0;i<L;i++){
        for(j=0;j<L;j++){
            ret[i][j]=1;
        }
    }
}

void reset_cluster_bool(int L, bool in_cluster[L][L], cluster_type cluster){
    for(int i = 0; i < cluster.size; i++){
        in_cluster[cluster.xval[i]][cluster.yval[i]] = false; //svuota la matrice in_cluster
    }
    free(cluster.xval);
    free(cluster.yval);
    cluster.xval=NULL;
    cluster.yval=NULL;
    cluster.size=0;     //size viene socrascritto in ogni caso
}

cluster_type build_cluster(int L, int L2, int ret[L][L], double beta, bool in_cluster[L][L]) {
    //int realloctimes=0;
    int lenght = 1, j, d;
    int x, y, x_near, y_near;
    int max_cls_lenght = 1024;     //lunghezza cluster dopo cui rialloca
    int newsize = 1, oldsize = 0;
    double P = 1 - exp(-2 * beta);

    cluster_type cluster;

    int* tmp_x=NULL; //puntatori temporanei per realloc
    int* tmp_y=NULL;
    
    int *cls_xval=malloc(max_cls_lenght*sizeof(int));   //alloco due array per l'estrazione del primo sito
    int *cls_yval=malloc(max_cls_lenght*sizeof(int));
    //printf("Pointers allocated");

    // vettori per i vicini: destra, sinistra, sotto, sopra
    int dx[4] = {0, 0, 1, -1};
    int dy[4] = {1, -1, 0, 0};

    //punto di partenza casuale e costruzione dell'array
    cls_xval[0] = rand() % L;   //estraggo primo sito
    cls_yval[0] = rand() % L;
    in_cluster[cls_xval[0]][cls_yval[0]] = true;    //segno su matrice booleana

    while(newsize > oldsize) { //fintanto che aggiungo nuovi siti
        for(j = oldsize; j < newsize; j++) { //scorro sull'array del cluster
            x = cls_xval[j];   //leggo le coordinate del sito aggiunto
            y = cls_yval[j];

            for(d = 0; d < 4; d++) {
                x_near = (x + dx[d] + L) % L;  // controllo vicini (down up right left)
                y_near = (y + dy[d] + L) % L;

                if(ret[x][y] == ret[x_near][y_near] && !in_cluster[x_near][y_near]) { //spin uguale e in_cluster=false
                    double w = (double)rand() / RAND_MAX;       //con probabilità w
                    if(w < P) {    
                    in_cluster[x_near][y_near] = true;    //segno sulla booleana   
                    if (lenght>=max_cls_lenght){       //rialloco memoria all'occorrenza (prima di aggiungere)
                        //printf("Realloc to %d\n", 2*max_cls_lenght);
                        max_cls_lenght=2*max_cls_lenght;
                        //printf("max_lenght updated. cluster long %d\n", lenght);
                        if (max_cls_lenght>L2) max_cls_lenght=L2;
                        tmp_x = realloc(cls_xval, max_cls_lenght * sizeof(int));    //rialloco il vettore
                        if (tmp_x == NULL) {
                            printf("Realloc failed\n");
                            free(cls_xval);
                            exit(1);
                        }
                        //printf("tmpx reallocated\n");
                        tmp_y = realloc(cls_yval, max_cls_lenght * sizeof(int));
                        if (tmp_y == NULL) {
                            printf("Realloc failed\n");
                            free(cls_yval);
                            exit(1);
                        }   
                        //printf("realloc done with tmp\n");
                        cls_xval = tmp_x;  //ripunto il vettore in caso di realloc
                        cls_yval = tmp_y;
                        //realloctimes++;
                        //printf("puntatori riassociati\n");
                    }
                    //printf("booleana messa\n");
                    cls_xval[lenght] = x_near;       //aggiungo coordinate al cluster
                    cls_yval[lenght] = y_near;
                    //printf("sito %d aggiunto\n", lenght);
                    lenght++;        //aumento la lunghezza del cluster
                    }
                }
            }
        }
        oldsize = newsize;
        newsize = lenght;
        if (newsize>L2){
            printf("newsize exploded!\n");
            free(cls_xval);
            free(cls_yval);
            exit(1);
        }
        //printf("newsize è %d\n", lenght);    
    }   //se non aggiunge niente, si ferma
    cluster.size=newsize;
    //printf("campo 1\n");
    cluster.xval=cls_xval;
    //printf("campo 2\n");
    cluster.yval=cls_yval;
    //printf("struct cluster costruita\n");
    //printf("%d,     ", realloctimes);
    return cluster;  // ritorna la dimensione finale del cluster e gli array coordinate
}

void flip_cluster(int L, int ret[L][L], cluster_type cluster){
    int i;
    for(i=0;i<cluster.size;i++){    //scorre i siti del cluster salvati nell'array e flippa
        ret[cluster.xval[i]][cluster.yval[i]]*=-1;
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

double magnetizzazione(int L, int L2, int ret[L][L]){  // calcolo magnetizzazione della configurazione
    int i,j,mag=0;
    for(i=0;i<L;i++){
        for(j=0;j<L;j++){
            mag+=ret[i][j];
        }
    }
return (double)mag/(double)L2;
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
cluster_type cluster;

int i,j;
double mag, en;        //densità di magnetizzazione ed energia (inizializzata)
char filename[100];
time_t start_time=time(NULL);

// inizializzazione reticolo
int ret[L][L];
init_ret(L,ret);
// inizializzazione reticolo appartenenza al cluster
bool in_cluster[L][L];
for(int ix = 0; ix < L; ix++){
    for(int iy = 0; iy < L; iy++){
        in_cluster[ix][iy] = false; //inizializzo a cluster nullo
    }
}

// calcolo magnetizzazione e energia
sprintf(filename, "b%.6lf_L%d_n%d_alloc.dat",beta,L,n);

FILE *fp;
fp=fopen(filename,"w");

for(i=0;i<cicli;i++){  // cicli
    for(j=0;j<n;j++){  // iterazioni nel singolo ciclo
        //printf("Entering build cluster ...\n");
        cluster=build_cluster(L, L2, ret, beta, in_cluster);  // creo il cluster
        //printf("Exit from build cluster\n");
        flip_cluster(L, ret, cluster);  // flippo il cluster
        if (j!=(n-1)) reset_cluster_bool(L, in_cluster, cluster);
    }
    mag=magnetizzazione(L, L2, ret);
    //printf("Entering energia ...");
    en=energia(L, ret);
    fprintf(fp,"%lf %lf\n",mag,en);

    //resetto e libero per nuova iterazione
    reset_cluster_bool(L, in_cluster, cluster);
}

fclose(fp);

time_t end_time=time(NULL);
time_t diff = end_time - start_time;

int hours =(int) diff / 3600;
int minutes =(int) (diff % 3600) / 60;
int seconds =(int) diff % 60;

printf("%s done! Elapsed time: %d h %d min %d sec \n", filename, hours, minutes, seconds);
fflush(stdout);
return 0;
}
