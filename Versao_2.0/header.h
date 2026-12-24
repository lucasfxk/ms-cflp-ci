#ifndef HEADER_H_INCLUDED
#define HEADER_H_INCLUDED

#define MAX_FAC 852
#define MAX_CLI 2102

// ----- ESTRUTURA SOLUÇÃO -----
typedef struct solucao{
    int matriz[MAX_CLI][4]; //Matriz de quádruplas <f1,f2,q1,q2> de cada cliente
    int vetorConsumoFac[MAX_FAC]; //Vetor da quantidade de carga consumida em cada Facilidade
    int fo;
} Solucao;

int num_fac;
int num_cli;
int num_incompat;
int num_pref;

int vet_capacidade[MAX_FAC]; //Capacidade máxima de uma facilidade
int vet_custo_fixo[MAX_FAC]; //Custo de abertura de Facilidade
int vet_demanda[MAX_CLI]; //Demanda total de cada cliente
int vet_aux_incompat[MAX_CLI]; //Vetor auxiliar da mat_incompat
int vet_aux_fac_pref[MAX_CLI]; //Vetor auxiliar da matriz fac_pref
int vet_aux_cli_pref[MAX_FAC]; //Vetor auxiliar da matriz cli_pref
int vet_aux_fac_viz[MAX_FAC] = {0}; //Vetor auxiliar da matriz de facilidades vizinhas

int mat_custo[MAX_CLI][MAX_FAC]; //Matriz de custo unitário [Cliente x Facilidade]
int mat_incompat[MAX_CLI][MAX_CLI]; //Matriz incompatibilidade [Cliente x Cliente]
int mat_bin_incompat[MAX_CLI][MAX_CLI]; //Matriz Binária de incompatibilidade [Cliente x Cliente]
int mat_fac_pref[MAX_CLI][MAX_FAC]; //Matriz de preferência de facilidade [Cliente x Facilidade]
int mat_cli_pref[MAX_FAC][MAX_CLI]; //Matriz de preferência de cliente [Facilidade x Cliente]
int mat_fac_viz[MAX_FAC][MAX_FAC]; //Matriz de facilidades vizinhas [Facilidade x Facilidade]



// ----- FUNÇÕES DE UTILIDADE -----
const int lambda = 8;
void criar_mat_pref();

const double beta_pref = 1.375;
void ler_dados();

void testar_dados(char* arq);
void criar_mat_viz();
void quicksortCentro(int* vetor,int* vetor2,int inicio, int fim);
void imprimirSolucao(Solucao& s);
void BestTransferMiope(Solucao& s, int& cliente, int& pos, int& f_o, int& new_fac);
//----------------------------------

// ----- FUNÇÕES BÁSICAS -----
void calcular_fo(Solucao &s);
void removerAbastecimento(Solucao& s, int& cliente, int& pos);
void inserirAbastecimento(Solucao& s, int& cliente, int& facilidade, int& q);
//----------------------------

// ----- FUNÇÕES CONSTRUTIVAS -----
const double fatorAmortizacao = 0.25;
const double janelaDeAceitacao = 0.288;
void construtivaGulosa(Solucao& s);
void construtivaAleatoriaGulosa(Solucao&);

void calcularCusto(int& cliente, int& facilidade, int& quantidade, int& custo);
void criarVetorDeIndex(int vetor[],int& tamanho);
void eCompativel(Solucao& s, int& cliente, int& facilidade, bool& compativel);
void montarMatrizSolucao(Solucao& s);
//---------------------------------

// ----- FUNÇÕES DE GERAR VIZINHO -----
const double p_SS = 0.580;
const double p_CF = 0.044;
void gerarVizinho(Solucao& s);


void gerarVizinhoMineReduced(Solucao& s, int& tamanho);
void gerarVizinhoChangeSupplier(Solucao& s);

const double b_SS = 0.45;
void gerarVizinhoSwapSuppliers(Solucao& s);

const double p_Cl = 0.019;
const double p_Op = 0.160;
void gerarVizinhoClopenFacilities(Solucao& s);
//-------------------------------------

// ----- FUNÇÕES DE BUSCA LOCAL -----
void buscaLocalChangeSuppliersPM(Solucao& s);
//-----------------------------------

// ----- HEURÍSTICAS -----
double tempoLimite;
void grasp(Solucao& s);

const double Tzero = 16.42;
const double Tfinal = 0.183;
const double a = 0.994;
double SAmax;
void simulatedAnnealing(Solucao& s);
//------------------------


#endif // HEADER_H_INCLUDED