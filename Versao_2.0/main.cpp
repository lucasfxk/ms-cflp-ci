#include <stdlib.h>
#include <stdio.h>
#include <memory.h>
#include <math.h>
#include <time.h>
#include <climits>
#include "header.h"

#define MAX(X,Y) ((X > Y) ? X : Y)
#define MIN(X,Y) ((X < Y) ? X : Y)

#define BETA 1

//const char arq[] = "../Instancias/cflp-ci_toy.txt";
const char arq[] = "../Instancias/wlp02.txt";

int main(){
    //srand(time(NULL));
    ler_dados();
    criar_mat_pref();
    criar_mat_viz();
    //testar_dados("");
    tempoLimite = 10 * sqrt(num_fac);

    Solucao s,temp;
    int tamanho = num_cli * 25 / 100;

    construtivaAleatoriaGulosa(s);
    imprimirSolucao(s);

    simulatedAnnealing(s);
    //grasp(s);
    imprimirSolucao(s);

    return 0;
}

void simulatedAnnealing(Solucao& s){
    Solucao melhor, temp;
    double T = Tzero, prob;
    int tamanhoRed = num_cli / 40;
    int delta;
    time_t h;
    SAmax = num_cli * num_fac * 20;

    h = clock();

    memcpy(&melhor, &s, sizeof(Solucao));
    memcpy(&temp, &s, sizeof(Solucao));

    while((double)(clock() - h) / CLOCKS_PER_SEC * 1.0 < tempoLimite){
        T = Tzero;
        while(T > Tfinal && (double)(clock() - h) / CLOCKS_PER_SEC * 1.0 < tempoLimite){
            printf("---------------------------%f---------------------------\n", T);
            for(int i=0; i < SAmax; i++){ //Executa SAmax iterações numa mesma temperatura
                memcpy(&temp, &s, sizeof(Solucao));

                gerarVizinho(temp);
                delta = temp.fo - s.fo;

                if(delta < 0){
                    memcpy(&s, &temp, sizeof(Solucao));

                    if(temp.fo < melhor.fo){
                        memcpy(&melhor, &temp, sizeof(Solucao));
                        printf("%i\n", melhor.fo);
                    }
                }else{
                    prob = (rand() % 1001) / 1000.0;
                    if(prob < exp((-delta)/T)){
                        memcpy(&s, &temp, sizeof(Solucao));
                    }
                }
            }

            T = T * a; // Resfria a uma taxa 'a'
        }
    }

    memcpy(&s, &melhor, sizeof(Solucao));
}

void grasp(Solucao &s){
    int tamanho = num_cli;
    Solucao melhor, temp;
    time_t h;

    h = clock();

    memcpy(&melhor, &s, sizeof(Solucao));

    while((double)(clock() - h) / CLOCKS_PER_SEC * 1.0 < tempoLimite){
        construtivaAleatoriaGulosa(temp);
        buscaLocalChangeSuppliersPM(temp);
        printf("%i\n", temp.fo);

        if(temp.fo < melhor.fo){
            memcpy(&melhor, &temp, sizeof(Solucao));
            printf("%i\n", melhor.fo);
        }
    }
    /*for(int x=0; x < tamanho; x++){
        construtivaAleatoriaGulosa(temp);
        buscaLocalChangeSuppliersPM(temp);
        printf("%i\n", temp.fo);

        if(temp.fo < melhor.fo){
            memcpy(&melhor, &temp, sizeof(Solucao));
            printf("%i\n", melhor.fo);
        }
    }*/

    memcpy(&s, &melhor, sizeof(Solucao));
}

void buscaLocalChangeSuppliersPM(Solucao& s){
    int tamanho = num_cli * num_fac * 10;
    int tamanhoRed = num_cli / 40;
    Solucao melhor,temp;

    memcpy(&melhor, &s, sizeof(Solucao));

    INICIO:

    for(int x=0; x < tamanho; x++){
        memcpy(&temp, &melhor, sizeof(Solucao));

        /*gerarVizinhoChangeSupplier(temp);
        gerarVizinhoSwapSuppliers(temp);*/
        gerarVizinho(temp);
        gerarVizinhoMineReduced(temp, tamanhoRed);

        if(temp.fo < melhor.fo){
            memcpy(&melhor, &temp, sizeof(Solucao));
            goto INICIO;
        }
    }

    memcpy(&s, &melhor, sizeof(Solucao));
}

void gerarVizinho(Solucao& s){
    double sorteio = rand() / (RAND_MAX + 1.0);  // [0, 1)

    if(sorteio < p_SS){
        gerarVizinhoSwapSuppliers(s);
    }else if(sorteio < p_SS + p_CF){
        gerarVizinhoClopenFacilities(s);
    }else{
        gerarVizinhoChangeSupplier(s);
    }
}

void gerarVizinhoClopenFacilities(Solucao& s){
    int f_o, f_c;
    int pos, q, fac;
    int indexcli, cliente;
    int old_fac, novaFac;
    bool compativel = false;
    double sort;
    Solucao temp;

    int vetIndex[num_cli];
    for(int x=0; x<num_cli; x++) vetIndex[x] = x;


    // Início:
    INICIO_CLOPEN : ;

    memcpy(&temp, &s, sizeof(Solucao));

    // Verifica se abre, fecha ou ambos
    do{
        sort = (rand() % 10000) / 10000.0;

        if(sort < p_Cl){
            f_o = -1;
    
            do{
                f_c = rand() % num_fac;
            }while(temp.vetorConsumoFac[f_c] == 0);
    
        }else if(sort < p_Cl + p_Op){
            f_c = -1;

            do{
                f_o = rand() % num_fac;
            }while(temp.vetorConsumoFac[f_o] > 0);

        }else{
            f_o = rand() % num_fac;
            f_c = mat_fac_viz[f_o][rand() % vet_aux_fac_viz[f_o]];

            if(temp.vetorConsumoFac[f_o] > 0){

                //swap entre f_o e f_c
                f_o ^= f_c;
                f_c ^= f_o;
                f_o ^= f_c;
            }
        }
    }while((f_o != -1 && temp.vetorConsumoFac[f_o] > 0) || 
            (f_c != -1 && temp.vetorConsumoFac[f_c] == 0));


    // Fase 1:
    if(f_c != -1){
        for(int idx=0; idx < num_cli; idx++){
            indexcli = (rand() % (num_cli - idx)) + idx;
            cliente = vetIndex[indexcli];
            vetIndex[indexcli] = vetIndex[idx];
            vetIndex[idx] = cliente;

            if(temp.matriz[cliente][0] == f_c){
                pos = 0;
            }else if(temp.matriz[cliente][1] == f_c){
                pos = 1;
            }else continue;

            old_fac = temp.matriz[cliente][pos];
            q = temp.matriz[cliente][pos + 2];

            // Procura uma nova facilidade (não encontrou = -1)
            BestTransferMiope(temp, cliente, pos, f_o, novaFac);

            if(novaFac == -1) goto INICIO_CLOPEN;

            // Realiza a transferência
            removerAbastecimento(temp, cliente, pos);
            inserirAbastecimento(temp, cliente, novaFac, q);
            if(temp.matriz[cliente][0] == temp.matriz[cliente][1]){ // Unifica se facilidades forem igual (w1 == w2)
                temp.matriz[cliente][2] += temp.matriz[cliente][3];
                temp.matriz[cliente][3] = 0;
                temp.matriz[cliente][1] = -1;
            }
        }
    }
    
    // Fase 2:
    if(f_o != -1){

        for(int idx=0; idx < vet_aux_cli_pref[f_o]; idx++){
            cliente = mat_cli_pref[f_o][idx];
            fac = 0;

            // Verifica Facilidade 2
            if(temp.matriz[cliente][1] != -1){
                pos = 1;
                old_fac = temp.matriz[cliente][pos];
                q = temp.matriz[cliente][pos + 2];

                if(vet_capacidade[f_o] - temp.vetorConsumoFac[f_o] >= q){
                    if(mat_custo[cliente][f_o] < mat_custo[cliente][old_fac]
                    || temp.vetorConsumoFac[old_fac] == q){

                        eCompativel(temp, cliente, f_o, compativel);
                        if(!compativel) continue;

                        if(mat_custo[cliente][temp.matriz[cliente][0]] > mat_custo[cliente][f_o]){
                            fac = 1;
                        }else{
                            fac = 0;
                        }

                        removerAbastecimento(temp, cliente, pos);
                        inserirAbastecimento(temp, cliente, f_o, q);
                        if(temp.matriz[cliente][0] == temp.matriz[cliente][1]){ // Unifica se facilidades forem igual (w1 == w2)
                            temp.matriz[cliente][2] += temp.matriz[cliente][3];
                            temp.matriz[cliente][3] = 0;
                            temp.matriz[cliente][1] = -1;
                        }
                    }
                }
            }
            

            old_fac = temp.matriz[cliente][fac];
            q = temp.matriz[cliente][fac + 2];

            if(vet_capacidade[f_o] - temp.vetorConsumoFac[f_o] >= q){
                if(mat_custo[cliente][f_o] < mat_custo[cliente][old_fac]
                || temp.vetorConsumoFac[old_fac] == q){

                    eCompativel(temp, cliente, f_o, compativel);
                    if(!compativel) continue;

                    removerAbastecimento(temp, cliente, fac);
                    inserirAbastecimento(temp, cliente, f_o, q);
                    if(temp.matriz[cliente][0] == temp.matriz[cliente][1]){ // Unifica se facilidades forem igual (w1 == w2)
                        temp.matriz[cliente][2] += temp.matriz[cliente][3];
                        temp.matriz[cliente][3] = 0;
                        temp.matriz[cliente][1] = -1;
                    }
                }
            }

            // Se encheu interrompe a busca
            if(temp.vetorConsumoFac[f_o] >= vet_capacidade[f_o]) break;
        }

        // Verifica Viabilidade
        if(temp.vetorConsumoFac[f_o] == 0) goto INICIO_CLOPEN;
    }

    memcpy(&s, &temp, sizeof(Solucao));
}

void gerarVizinhoSwapSuppliers(Solucao& s){
    int cliente1, cliente2;
    int fac1, fac2;
    int pos1, pos2;
    int q1, q2;
    int numIncompativel1 = 0, numIncompativel2 = 0;
    int aux;

    int achou = false;
    while(!achou){

        // Define o cliente1, pos1, fac1 e q1
        cliente1 = rand() % num_cli;
        if(s.matriz[cliente1][1] == -1){
            pos1 = 0;
        } else {
            pos1 = ((rand() % 100) / 100.0 <= b_SS) ? 1 : (rand() % 2);
        }
        fac1 = s.matriz[cliente1][pos1];
        q1 = s.matriz[cliente1][pos1 + 2];
    
        // Define o cliente2, pos2, fac2 e q2
        do{
            cliente2 = mat_cli_pref[fac1][rand() % vet_aux_cli_pref[fac1]];
        }while(cliente2 == cliente1);
        if(s.matriz[cliente2][1] == -1){
            pos2 = 0;
        } else {
            pos2 = ((rand() % 100) / 100.0 <= b_SS) ? 1 : (rand() % 2);
        }
        fac2 = s.matriz[cliente2][pos2];
        q2 = s.matriz[cliente2][pos2 + 2];

        // Verificação de viabilidade
        if(fac1 == fac2
        || vet_capacidade[fac1] - s.vetorConsumoFac[fac1] < q2 - q1
        || vet_capacidade[fac2] - s.vetorConsumoFac[fac2] < q1 - q2
        ) continue;
        
        numIncompativel1 = 0;
        for(int i=0; i < vet_aux_incompat[cliente1]; i++){
            int cliIncompativel = mat_incompat[cliente1][i];

            if(s.matriz[cliIncompativel][0] == fac2 || s.matriz[cliIncompativel][1] == fac2){
                numIncompativel1++;
            }
        }
        numIncompativel2 = 0;
        for(int j=0; j < vet_aux_incompat[cliente2]; j++){
            int cliIncompativel = mat_incompat[cliente2][j];

            if(s.matriz[cliIncompativel][0] == fac1 || s.matriz[cliIncompativel][1] == fac1){
                numIncompativel2++;
            }
        }

        if(!(numIncompativel1 == 1 && numIncompativel2 == 1 && mat_bin_incompat[cliente1][cliente2])
        && !(numIncompativel1 == 0 && numIncompativel2 == 0)) continue;


        // Aplicação do movimento
        s.matriz[cliente1][pos1] = fac2;
        s.matriz[cliente2][pos2] = fac1;

        s.vetorConsumoFac[fac1] += q2 - q1;
        s.vetorConsumoFac[fac2] += q1 - q2;

        s.fo += q1 * (mat_custo[cliente1][fac2] - mat_custo[cliente1][fac1]) + q2 * (mat_custo[cliente2][fac1] - mat_custo[cliente2][fac2]);

        // Tratamento para facilidades iguals (mesclar)
        if(s.matriz[cliente1][0] == s.matriz[cliente1][1]){
            s.matriz[cliente1][2] += s.matriz[cliente1][3];
            s.matriz[cliente1][3] = 0;
            s.matriz[cliente1][1] = -1;
        }
        if(s.matriz[cliente2][0] == s.matriz[cliente2][1]){
            s.matriz[cliente2][2] += s.matriz[cliente2][3];
            s.matriz[cliente2][3] = 0;
            s.matriz[cliente2][1] = -1;
        }

        // Reordenação das facilidades em cliente
        if(s.matriz[cliente1][1] != -1
        && mat_custo[cliente1][s.matriz[cliente1][0]] > mat_custo[cliente1][s.matriz[cliente1][1]]
        ){
            aux = s.matriz[cliente1][0];
            s.matriz[cliente1][0] = s.matriz[cliente1][1];
            s.matriz[cliente1][1] = aux;

            aux = s.matriz[cliente1][2];
            s.matriz[cliente1][2] = s.matriz[cliente1][3];
            s.matriz[cliente1][3] = aux;
        }

        if(s.matriz[cliente2][1] != -1
        && mat_custo[cliente2][s.matriz[cliente2][0]] > mat_custo[cliente2][s.matriz[cliente2][1]]
        ){
            aux = s.matriz[cliente2][0];
            s.matriz[cliente2][0] = s.matriz[cliente2][1];
            s.matriz[cliente2][1] = aux;

            aux = s.matriz[cliente2][2];
            s.matriz[cliente2][2] = s.matriz[cliente2][3];
            s.matriz[cliente2][3] = aux;
        }

        achou = true;
    }
}

void gerarVizinhoChangeSupplier(Solucao& s){
    int pos;
    int cliente, facNova, facAntiga;
    int qFacNova, qFac1, qTotal;
    bool achou, compativel;

    achou = false;
    while(!achou){

        //Sorteamento dos valores
        cliente = rand() % num_cli;
        pos = (s.matriz[cliente][1] == -1) ? (rand() % 2) : 1 ; // Se houver 2 facilidades, sempre escolher a segunda
        facNova = mat_fac_pref[cliente][rand() % vet_aux_fac_pref[cliente]];
        facAntiga = s.matriz[cliente][pos];

        // Verificação de Viabilidade
        if(facNova == s.matriz[cliente][0] || facNova == s.matriz[cliente][1]
        || vet_capacidade[facNova] - s.vetorConsumoFac[facNova] <= 0 // Precisa ter alguma capacidade residual: Res(facNova)> 0 
        ) continue;

        eCompativel(s, cliente, facNova, compativel);
        if(!compativel) continue;

        
        // Caso o cliente tenha 2 faciliades e posição é 2º
        if(pos == 1 && s.matriz[cliente][1] != -1){
            int fac1 = s.matriz[cliente][0];

            if((vet_capacidade[fac1] - s.vetorConsumoFac[fac1])
            + (vet_capacidade[facNova] - s.vetorConsumoFac[facNova]) // (capacidade de Fac1 + facNova) < (demanda de cliente)
            < s.matriz[cliente][3]) continue;

            qTotal = s.matriz[cliente][3];
            if(mat_custo[cliente][facNova] <= mat_custo[cliente][fac1]){ // Se custo de facNova for melhor
                qFacNova = MIN(vet_capacidade[facNova] - s.vetorConsumoFac[facNova], qTotal);
                qFac1 = qTotal - qFacNova; 
            }else{
                qFac1 = MIN(vet_capacidade[fac1] - s.vetorConsumoFac[fac1], qTotal);
                qFacNova = qTotal - qFac1;
            }
            
            removerAbastecimento(s, cliente, pos);
            s.matriz[cliente][2] += qFac1;
            s.vetorConsumoFac[fac1] += qFac1;
            s.fo += qFac1 * mat_custo[cliente][fac1];

            if(qFacNova > 0) inserirAbastecimento(s, cliente, facNova, qFacNova); // Não insere se sobrar nada para facNova

            achou = true;


        // Caso o cliente tenha 1 faciliades e posição é 1º
        } else if(pos == 0 && s.matriz[cliente][1] == -1){

            // Verifica Residual(facNova) >= q1
            if(vet_capacidade[facNova] - s.vetorConsumoFac[facNova] < s.matriz[cliente][2]) continue;

            qTotal = s.matriz[cliente][2];
            removerAbastecimento(s, cliente, pos);
            inserirAbastecimento(s, cliente, facNova, qTotal);

            achou = true;


        // Caso o cliente tenha 1 faciliades e posição é 2º
        } else {

            // Caso o custo da facNova seja maior que fac1
            if(mat_custo[cliente][facNova] > mat_custo[cliente][s.matriz[cliente][0]]) continue;

            qTotal = s.matriz[cliente][2];
            qFacNova = MIN(vet_capacidade[facNova] - s.vetorConsumoFac[facNova], s.matriz[cliente][2] - 1); //min( R(w) , d - 1 )
            qFac1 = qTotal - qFacNova;
            
            if(qFacNova <= 0) continue;

            s.fo -= qFacNova * mat_custo[cliente][s.matriz[cliente][0]];
            s.matriz[cliente][2] = qFac1;
            s.vetorConsumoFac[s.matriz[cliente][0]] -= qFacNova;
            inserirAbastecimento(s, cliente, facNova, qFacNova);
        
            achou = true;
        }
    }
}

void gerarVizinhoMineReduced(Solucao& s, int& tamanho){ //Avaliar o uso do nome "MineReduced"
    Solucao temp;
    memcpy(&temp, &s, sizeof(Solucao));

    int vetorIndex[tamanho], vetorIndexGlobal[num_cli];
    int cliente, facilidade, fac1, fac2;
    int index,indexFac;
    int vetorFac[num_fac],vetorBinarioFac[num_fac];
    int auxVetorFac=0;
    
    //Fase de Seleção de Clientes
    for(int x=0; x < num_cli; x++) vetorIndexGlobal[x] = x;
    for(int idx=0; idx < tamanho; idx++){
        index = rand() % (num_cli - idx) + idx;
        cliente = vetorIndexGlobal[index];
        vetorIndexGlobal[index] = vetorIndexGlobal[idx];
        vetorIndexGlobal[idx] = cliente;

        vetorIndex[idx] = cliente;
    }

    // Fase de Desconexão
    memset(&vetorBinarioFac, 0, sizeof(vetorBinarioFac));
    for(int cli=0; cli < tamanho; cli++){
        cliente = vetorIndex[cli];
        fac1 = temp.matriz[cliente][0];
        fac2 = temp.matriz[cliente][1];


        if(fac2 != -1){
            temp.vetorConsumoFac[fac2] -= temp.matriz[cliente][3]; //Retira carga da facilidade
            temp.fo -= mat_custo[cliente][fac2] * temp.matriz[cliente][3]; //retira o valor da FO
            temp.matriz[cliente][1] = -1; //Retira facilidade de cliente
            temp.matriz[cliente][3] = 0; //Retira carga da facilidade de cliente

            if(!vetorBinarioFac[fac2]){ //Caso não contenha
                vetorFac[auxVetorFac] = fac2;
                auxVetorFac++;
                vetorBinarioFac[fac2] = 1;
            }
        }

        if(fac1 != -1){ //Talvez não precise, considerar remoção
            temp.vetorConsumoFac[fac1] -= temp.matriz[cliente][2]; //Retira carga da facilidade
            temp.fo -= mat_custo[cliente][fac1] * temp.matriz[cliente][2]; //retira o valor da FO
            temp.matriz[cliente][0] = -1; //Retira facilidade de cliente
            temp.matriz[cliente][2] = 0; //Retira carga da facilidade de cliente

            if(!vetorBinarioFac[fac1]){ //Caso não contenha
                vetorFac[auxVetorFac] = fac1;
                auxVetorFac++;
                vetorBinarioFac[fac1] = 1;
            }
        }
    }
    for(int x=0; x < auxVetorFac; x++){
        if(temp.vetorConsumoFac[vetorFac[x]] == 0){
            temp.fo -= vet_custo_fixo[vetorFac[x]];
        }
    }

    // Fase de Reconexão
    bool achou = false;
    bool compativel=false;
    int quantidade;
    int custo, melhorCusto, melhorFac, facAleatoria;
    int cargaTotal=0, cargaAtual=0;
    int vetorIndexFac[num_fac];
    for(int x=0; x<num_fac; x++) vetorIndexFac[x] = x;
    for(int x=0; x<num_cli;x++)cargaTotal += vet_demanda[x];
    for(int x=0; x<num_fac; x++)cargaAtual += temp.vetorConsumoFac[x];

    while(cargaAtual < cargaTotal){

        for(int i=0; i < tamanho; i++){
            index = rand() % (tamanho - i) + i;
            cliente = vetorIndex[index];
            vetorIndex[index] = vetorIndex[i];
            vetorIndex[i] = cliente;

            if(vet_demanda[cliente] - (temp.matriz[cliente][2] + temp.matriz[cliente][3]) <= 0) continue;
    
            achou = false;
            melhorCusto = INT_MAX;
            for(int j=0; j < auxVetorFac; j++){
                indexFac = rand() % (auxVetorFac - j) + j;
                facilidade = vetorFac[indexFac];
                vetorFac[indexFac] = vetorFac[j];
                vetorFac[j] = facilidade;
    
                if(vet_capacidade[facilidade] - temp.vetorConsumoFac[facilidade] <= 0
                || (temp.matriz[cliente][0] != -1 && vet_demanda[cliente] - temp.matriz[cliente][2] > vet_capacidade[facilidade] - temp.vetorConsumoFac[facilidade])
                || temp.matriz[cliente][0] == facilidade) continue;

                eCompativel(temp, cliente, facilidade, compativel);
                if(!compativel) continue;

                custo = mat_custo[cliente][facilidade];

                if(custo < melhorCusto){
                    melhorCusto = custo;
                    melhorFac = facilidade;

                    achou = true;
                }
            }

            if(achou){
                quantidade = MIN(
                                    vet_demanda[cliente] - (temp.matriz[cliente][2] + temp.matriz[cliente][3]),
                                    vet_capacidade[melhorFac] - temp.vetorConsumoFac[melhorFac]
                                );
                
                inserirAbastecimento(temp,cliente,melhorFac,quantidade);
                cargaAtual += quantidade;
            }else{
                for(int j=0; j < num_fac; j++){
                    indexFac = rand() % (num_fac - j) + j;
                    facilidade = vetorIndexFac[indexFac];
                    vetorIndexFac[indexFac] = vetorIndexFac[j];
                    vetorIndexFac[j] = facilidade;

                    if(facilidade == temp.matriz[cliente][0]) continue;

                    eCompativel(temp, cliente, facilidade, compativel);
                    if(!compativel) continue;

                    quantidade = vet_demanda[cliente] - (temp.matriz[cliente][2] + temp.matriz[cliente][3]);
                    inserirAbastecimento(temp, cliente, facilidade, quantidade);

                    temp.fo += BETA * MAX(0, temp.vetorConsumoFac[facilidade] - vet_capacidade[facilidade]);

                    cargaAtual += quantidade;
                    achou = true;
                    break;
                }
                if(!achou){
                    return;
                }
            }
        }
    }

    // Facilidades Fechadas (remoção do custo de abertura)
    /*for(int x=0; x < auxVetorFac; x++){
        if(temp.vetorConsumoFac[vetorFac[x]] == 0){
            temp.fo -= vet_custo_fixo[vetorFac[x]];
        }
    }*/

    memcpy(&s, &temp, sizeof(Solucao));
}

void construtivaAleatoriaGulosa(Solucao& s){
    int contMelhor;
    int melhorCli, melhorFac;
    int quantidade;
    int facAleatoria;
    double custo, melhorCusto;
    bool compativel = false, achou = false;
    s.fo = 0;

    int cargaTotal=0, cargaAtual=0;
    for(int x=0;x<num_cli;x++)cargaTotal += vet_demanda[x];
    

    int indexCli[num_cli], indexFac[num_fac];
    criarVetorDeIndex(indexCli,num_cli);
    criarVetorDeIndex(indexFac, num_fac);

    memset(s.vetorConsumoFac, 0, sizeof(s.vetorConsumoFac));
    montarMatrizSolucao(s);

    while(cargaAtual < cargaTotal){


        for(int i=0; i < num_cli; i++){
            int idxCli = (rand() % (num_cli - i)) + i;
            int cli = indexCli[idxCli];
            indexCli[idxCli] = indexCli[i];
            indexCli[i] = cli;

            if(vet_demanda[cli] - (s.matriz[cli][2] + s.matriz[cli][3]) <= 0) continue;

            contMelhor = 0;
            achou = false;
            melhorCusto = INT_MAX;
            for(int j=0; j < num_fac; j++){
                int idxFac = (rand() % (num_fac - j)) + j;
                int fac = indexFac[idxFac];
                indexFac[idxFac] = indexFac[j];
                indexFac[j] = fac;

                
                if(vet_capacidade[fac] - s.vetorConsumoFac[fac] <= 0
                || (s.matriz[cli][0] != -1 && vet_demanda[cli] - s.matriz[cli][2] > vet_capacidade[fac] - s.vetorConsumoFac[fac])
                || s.matriz[cli][0] == fac) continue;

                eCompativel(s, cli, fac, compativel);
                if(!compativel) continue;


                custo = mat_custo[cli][fac];
                if(s.vetorConsumoFac[fac] == 0){
                    custo += fatorAmortizacao * vet_custo_fixo[fac] * MIN(vet_demanda[cli] - s.matriz[cli][2], vet_capacidade[fac] - s.vetorConsumoFac[fac]) / vet_capacidade[fac];
                }

                if(custo < melhorCusto){
                    melhorCusto = custo;
                    melhorCli = cli;
                    melhorFac = fac;

                    contMelhor = 1;
                    achou = true;
                }else if(custo < melhorCusto + janelaDeAceitacao){
                    contMelhor++;

                    if((rand() % 1000)/(double) 1000 <= (1 / (double) contMelhor)){
                        melhorCli = cli;
                        melhorFac = fac;

                        achou = true;
                    }
                }
            }


            if(achou){
                quantidade = MIN(
                                    vet_demanda[melhorCli] - (s.matriz[melhorCli][2] + s.matriz[melhorCli][3]),
                                    vet_capacidade[melhorFac] - s.vetorConsumoFac[melhorFac]
                                );
                
                inserirAbastecimento(s,melhorCli,melhorFac,quantidade);
                cargaAtual += quantidade;
            }else{
                do{
                    facAleatoria = rand() % num_fac;
                    eCompativel(s, cli, facAleatoria, compativel);
                }while(!compativel || facAleatoria == s.matriz[cli][0]);
                
                quantidade = vet_demanda[cli] - (s.matriz[cli][2] + s.matriz[cli][3]);
                inserirAbastecimento(s, cli, facAleatoria, quantidade);
                cargaAtual += quantidade;
            }
        }
    }

    calcular_fo(s);
}

void construtivaGulosa(Solucao& s){
    int nFalha = 0;
    int melhorCli, melhorFac;
    int quantidade;
    double custo, melhorCusto;
    bool compativel = false, achou = false;
    s.fo = 0;

    int cargaTotal=0, cargaAtual=0;
    for(int x=0;x<num_cli;x++)cargaTotal += vet_demanda[x];
    

    int indexCli[num_cli], indexFac[num_fac];
    criarVetorDeIndex(indexCli,num_cli);
    criarVetorDeIndex(indexFac, num_fac);

    memset(s.vetorConsumoFac, 0, sizeof(s.vetorConsumoFac));
    montarMatrizSolucao(s);

    while(cargaAtual < cargaTotal){
        achou = false;
        melhorCusto = INT_MAX;

        for(int cli=0; cli < num_cli; cli++){

            if(vet_demanda[cli] <= (s.matriz[cli][2] + s.matriz[cli][3])) continue; 

            
            for(int fac=0; fac < num_fac; fac++){

                if(vet_capacidade[fac] - s.vetorConsumoFac[fac] <= 0
                || (s.matriz[cli][0] != -1 && vet_demanda[cli] - s.matriz[cli][2] > vet_capacidade[fac] - s.vetorConsumoFac[fac])
                || s.matriz[cli][0] == fac) continue;

                eCompativel(s, cli, fac, compativel);
                if(!compativel) continue;


                custo = mat_custo[cli][fac];
                if(s.vetorConsumoFac[fac] == 0){
                    custo += fatorAmortizacao * vet_custo_fixo[fac] * MIN(vet_demanda[cli] - s.matriz[cli][2], vet_capacidade[fac] - s.vetorConsumoFac[fac]) / vet_capacidade[fac];
                }

                if(custo < melhorCusto){
                    melhorCusto = custo;
                    melhorCli = cli;
                    melhorFac = fac;

                    achou = true;
                }
            }
        }

        if(achou){
            quantidade = MIN(
                                vet_demanda[melhorCli] - (s.matriz[melhorCli][2] + s.matriz[melhorCli][3]),
                                vet_capacidade[melhorFac] - s.vetorConsumoFac[melhorFac]
                            );
            
            inserirAbastecimento(s,melhorCli,melhorFac,quantidade);
            cargaAtual += quantidade;
        }else{
            break;
        }
    }

    if(!achou){
        for(int cli=0; cli<num_cli; cli++){
            if(vet_demanda[cli] <= s.matriz[cli][2] + s.matriz[cli][3]) continue;
            int facAleatoria;

            do{
                facAleatoria = rand() % num_fac;
                eCompativel(s, cli, facAleatoria, compativel);
            }while(!compativel || facAleatoria == s.matriz[cli][0]);
            
            quantidade = vet_demanda[cli] - (s.matriz[cli][2] + s.matriz[cli][3]);
            inserirAbastecimento(s, cli, facAleatoria, quantidade);
        }
    }
    
    calcular_fo(s);
}

void BestTransferMiope(Solucao& s, int& cliente, int& pos, int& f_o, int& new_fac){
    int melhorFac = -1, melhorCusto = INT_MAX;
    int fac, old_fac;
    int q, custo;
    bool compativel;

    old_fac = s.matriz[cliente][pos];
    q = s.matriz[cliente][pos + 2];

    for(int idx=0; idx < vet_aux_fac_pref[cliente]; idx++){
        fac = mat_fac_pref[cliente][idx];

        if(vet_capacidade[fac] - s.vetorConsumoFac[fac] >= q
        && fac != old_fac){
            if(s.vetorConsumoFac[fac] > 0 || fac == f_o){
                eCompativel(s, cliente, fac, compativel);

                if(compativel){
                    new_fac = fac;
                    return;
                }
            }else{
                custo = vet_custo_fixo[fac] + q * mat_custo[cliente][fac];

                if(custo < melhorCusto){
                    melhorFac = fac;
                    melhorCusto = custo;
                }
            }
        }
    }

    new_fac = melhorFac;
}

void testar_dados(char* arq){
    FILE* arquivo;
    if(arq == ""){
        arquivo = stdout;
    }else{
        arquivo = fopen(arq,"w");
    }

    fprintf(arquivo, "Facilities = %i;\n", num_fac);
    fprintf(arquivo,"Customers = %i;\n\n",num_cli);

    fprintf(arquivo, "Capacity = [");
    for (int x = 0; x < num_fac; x++) {
        fprintf(arquivo, "%d", vet_capacidade[x]);
        if (x < num_fac - 1) fprintf(arquivo, ", ");
    }
    fprintf(arquivo, "];\n");

    fprintf(arquivo, "FixedCost = [");
    for (int x = 0; x < num_fac; x++) {
        fprintf(arquivo, "%d", vet_custo_fixo[x]);
        if (x < num_fac - 1) fprintf(arquivo, ", ");
    }
    fprintf(arquivo, "];\n");

    fprintf(arquivo, "Demand = [");
    for (int x = 0; x < num_cli; x++) {
        fprintf(arquivo, "%d", vet_demanda[x]);
        if (x < num_cli - 1) fprintf(arquivo, ", ");
    }
    fprintf(arquivo, "];\n");

    fprintf(arquivo, "ShippingCost = [|");
    for (int x = 0; x < num_cli; x++) {
        for (int y = 0; y < num_fac; y++) {
            fprintf(arquivo, "%d", mat_custo[x][y]);
            if (y < num_fac - 1) fprintf(arquivo, ", ");
        }
        if (x < num_cli - 1) {
            fprintf(arquivo, "\n              |");
        } else {
            fprintf(arquivo, "|];\n");
        }
    }

    fprintf(arquivo, "\n");
    fprintf(arquivo, "Incompatibilities = %d;\n", num_incompat);
    fprintf(arquivo, "IncompatiblePairs = [|");
    int primeiro = 1;
    for (int i = 0; i < num_cli; i++) {
        for (int j = i + 1; j < num_cli; j++) {
            if (mat_bin_incompat[i][j]) {
                if (!primeiro) fprintf(arquivo, "|");
                fprintf(arquivo, "%d, %d", i + 1, j + 1);
                primeiro = 0;
            }
        }
    }
    fprintf(arquivo, "|];\n");

    if (arq != "") fclose(arquivo);

    fclose(arquivo);

}

void ler_dados(){
    FILE* arquivo = fopen(arq,"r");
    char lixo;

    fscanf(arquivo,"Facilities = %i;\n",&num_fac);
    fscanf(arquivo,"Customers = %i;\n\n",&num_cli);

    fscanf(arquivo,"Capacity = [");
    for(int x=0; x<num_fac; x++){
        fscanf(arquivo,"%i, ",&vet_capacidade[x]);
    }
    fscanf(arquivo,"];\n");
    
    fscanf(arquivo,"FixedCost = [");
    for(int x=0; x<num_fac; x++){
        fscanf(arquivo, "%i, ",&vet_custo_fixo[x]);
    }
    fscanf(arquivo,"];\n");

    fscanf(arquivo,"Demand = [");
    for(int x=0; x<num_cli; x++){
        fscanf(arquivo,"%i, ", &vet_demanda[x]);
    }
    fscanf(arquivo,"];\n");

    fscanf(arquivo,"ShippingCost = [|");
    for(int x=0; x<num_cli;x++){
        for(int y=0; y<num_fac; y++){
            fscanf(arquivo,"%i%*[, \t\n] ", &mat_custo[x][y]);
        }
        fscanf(arquivo,"|");
    }
    fscanf(arquivo,"];\n");

    fscanf(arquivo,"Incompatibilities = ");
    fscanf(arquivo,"%i;\n",&num_incompat);

    fscanf(arquivo,"IncompatiblePairs = [|");
    int cli_1,cli_2;
    memset(&vet_aux_incompat,0,sizeof(vet_aux_incompat));
    memset(&mat_bin_incompat,0,sizeof(mat_bin_incompat));
    for(int x=0; x<num_incompat; x++){
        fscanf(arquivo,"%i, %i |",&cli_1,&cli_2);
        cli_1--; //Possível erro
        cli_2--; //Possível erro
        mat_incompat[cli_1][vet_aux_incompat[cli_1]] = cli_2;
        vet_aux_incompat[cli_1]++;

        //A relação de incompatibilidade é simétrica (Equação 11)
        mat_incompat[cli_2][vet_aux_incompat[cli_2]] = cli_1;
        vet_aux_incompat[cli_2]++;

        mat_bin_incompat[cli_1][cli_2] = 1;
        mat_bin_incompat[cli_2][cli_1] = 1;
    }
    fclose(arquivo);

    num_pref = (int)(beta_pref * (int)sqrt((double)num_fac));
}

void criar_mat_pref(){
    int vet_temp[num_fac]; //Vetor cópia dos custos
    int vet_index[num_fac]; //Vetor de índices (referente ao vet_temp)

    //Inicia vetores auxiliares com valor 0
    memset(&vet_aux_fac_pref,0,sizeof(vet_aux_fac_pref));
    memset(&vet_aux_cli_pref,0,sizeof(vet_aux_cli_pref));


    for(int x=0; x<num_cli; x++){ //Copia valores de distância de cada facilidade
        for(int y=0; y<num_fac; y++){
                vet_temp[y] = mat_custo[x][y];
                vet_index[y] = y;
        }
        quicksortCentro(vet_temp,vet_index,0,num_fac-1);

        for(int y=0; y<num_fac; y++){
            if((y <= num_pref || vet_temp[y] <= vet_temp[0] + lambda)){
                //Adiciona facilidade na lista de preferência (p/ cada cliente)
                mat_fac_pref[x][vet_aux_fac_pref[x]] = vet_index[y];
                vet_aux_fac_pref[x]++;
                
                //Adiciona cliente na lista de preferência (p/ cada facilidade)
                mat_cli_pref[vet_index[y]][vet_aux_cli_pref[vet_index[y]]] = x;
                vet_aux_cli_pref[vet_index[y]]++;
            }else{
                break;
            }
        }
    }

    // Ordena os clientes de mat_cli_pref
    for(int f=0; f<num_fac; f++){
        int custos[MAX_CLI];

        for(int i=0; i<vet_aux_cli_pref[f]; i++){
            custos[i] = mat_custo[mat_cli_pref[f][i]][f];
        }

        quicksortCentro(custos, mat_cli_pref[f], 0, vet_aux_cli_pref[f]-1);
    }
}

void criar_mat_viz(){
    int existe;
    int fac1,fac2;

    for(int cli=0; cli<num_cli; cli++){
        for(int idx_fac1=0; idx_fac1<vet_aux_fac_pref[cli]; idx_fac1++){
            fac1 = mat_fac_pref[cli][idx_fac1];
            for(int idx_fac2=idx_fac1 + 1; idx_fac2<vet_aux_fac_pref[cli]; idx_fac2++){
                fac2 = mat_fac_pref[cli][idx_fac2];
                existe = 0;
                for(int x=0; x<vet_aux_fac_viz[fac1]; x++){ //Verifica todas as fac vizinhas de fac1
                    if(mat_fac_viz[fac1][x] == fac2){
                        existe = 1;
                        break;
                    }
                }

                if(!existe){
                    mat_fac_viz[fac1][vet_aux_fac_viz[fac1]] = fac2;
                    vet_aux_fac_viz[fac1]++;

                    mat_fac_viz[fac2][vet_aux_fac_viz[fac2]] = fac1;
                    vet_aux_fac_viz[fac2]++;
                }
            }
        }
    }
}

void quicksortCentro(int* vetor,int* vetor2,int inicio, int fim){
    if(fim-inicio>=1){
        int l=inicio, r=fim, pivo=vetor[inicio + (fim - inicio) / 2], aux=0;

        /*Posiciona os valores menores que o pivo � sua esquerda e,
        � sua direita, os valores maiores*/
        while(l <= r){

            //Encontra um valor menor que o piv� no vetor � direita
            while(vetor[l] < pivo){
                l++;
            }

            //Encontra um valor maior que o piv� no vetor � esquerda
            while(vetor[r] > pivo){
                r--;
            }

            //Permuta os valores encontrados
            if(l<=r){
                aux = vetor[r];
                vetor[r] = vetor[l];
                vetor[l] = aux;
                //Implementação para o problema atual
                aux = vetor2[r];
                vetor2[r] = vetor2[l];
                vetor2[l] = aux;
                //-----------------
                l++;
                r--;
            }
        }

        //Executa recursivamente o vetor do lado esquerdo ao pivo
        quicksortCentro(vetor,vetor2,inicio,l-1);

        //Executa recursivamente o vetor do lado direito ao pivo
        quicksortCentro(vetor,vetor2,l,fim);
    }
}

void calcular_fo(Solucao &s){
    s.fo = 0;
    memset(&s.vetorConsumoFac, 0, sizeof(s.vetorConsumoFac));


    //Somatório do custo por carga
    for(int cli=0; cli < num_cli; cli++){
        s.fo += s.matriz[cli][2] * mat_custo[cli][s.matriz[cli][0]]; //Suponho que sempre haverá pelo menos uma facilidade
        s.vetorConsumoFac[s.matriz[cli][0]] += s.matriz[cli][2];

        if(s.matriz[cli][1] != -1){
            s.fo += s.matriz[cli][3] * mat_custo[cli][s.matriz[cli][1]];
            s.vetorConsumoFac[s.matriz[cli][1]] += s.matriz[cli][3];
        }
    }

    //Somatório de custo fixo
    for(int fac=0; fac < num_fac; fac++){
        s.fo += MIN(s.vetorConsumoFac[fac], 1) * vet_custo_fixo[fac];

        //Penalidades
        s.fo += MAX(0, s.vetorConsumoFac[fac] - vet_capacidade[fac]) * BETA;
    }
}

void calcularCusto(int& cliente, int& facilidade, int& quantidade, int& custo){
    custo = mat_custo[cliente][facilidade] * quantidade;
}

void criarVetorDeIndex(int vetor[],int& tamanho){
    for(int i=0; i<tamanho; i++){
        vetor[i] = i;
    }
}

void eCompativel(Solucao& s, int& cliente, int& facilidade, bool& compativel){
    for(int i=0; i < vet_aux_incompat[cliente]; i++){
        int cliIncompativel = mat_incompat[cliente][i];

        if(s.matriz[cliIncompativel][0] == facilidade || s.matriz[cliIncompativel][1] == facilidade){
            compativel = false;
            return;
        }
    }

    compativel = true;
}

void montarMatrizSolucao(Solucao& s){
    for(int i=0; i < num_cli; i++){
        s.matriz[i][0] = s.matriz[i][1] = -1;
        s.matriz[i][2] = s.matriz[i][3] = 0;
    }
}

void removerAbastecimento(Solucao& s, int& cliente, int& pos){
    int facAntiga = s.matriz[cliente][pos];
    int qAntigo = s.matriz[cliente][pos + 2];
    int aux;

    s.matriz[cliente][pos] = -1;
    s.matriz[cliente][pos + 2] = 0;

    s.vetorConsumoFac[facAntiga] -= qAntigo;
    s.fo -= mat_custo[cliente][facAntiga] * qAntigo;
    if(s.vetorConsumoFac[facAntiga] == 0) s.fo -= vet_custo_fixo[facAntiga];

    if(s.matriz[cliente][0] == -1 && s.matriz[cliente][1] != -1){
        aux = s.matriz[cliente][1];
        s.matriz[cliente][1] = s.matriz[cliente][0];
        s.matriz[cliente][0] = aux;

        aux = s.matriz[cliente][3];
        s.matriz[cliente][3] = s.matriz[cliente][2];
        s.matriz[cliente][2] = aux;
    }
}

void inserirAbastecimento(Solucao& s, int& cliente, int& facilidade, int& q){
    if(s.vetorConsumoFac[facilidade] == 0 && q > 0){
        s.fo += vet_custo_fixo[facilidade];
    }

    if(s.matriz[cliente][0] == -1){
        s.matriz[cliente][0] = facilidade;
        s.matriz[cliente][2] = q;
    }else{
        s.matriz[cliente][1] = facilidade;
        s.matriz[cliente][3] = q;


        if(mat_custo[cliente][s.matriz[cliente][0]] > mat_custo[cliente][s.matriz[cliente][1]]){
            int temp;

            temp = s.matriz[cliente][0];
            s.matriz[cliente][0] = s.matriz[cliente][1];
            s.matriz[cliente][1] = temp;

            temp = s.matriz[cliente][2];
            s.matriz[cliente][2] = s.matriz[cliente][3];
            s.matriz[cliente][3] = temp;
        }
    }

    s.vetorConsumoFac[facilidade] += q;
    s.fo += mat_custo[cliente][facilidade] * q;

}

void imprimirSolucao(Solucao& s){
    printf("\nMATRIZ:\n");
    for(int x=0; x<num_cli; x++){
        printf("%i\t%i\t%i\t%i\n",s.matriz[x][0],s.matriz[x][1],s.matriz[x][2],s.matriz[x][3]);
    }

    printf("\nCONSUMO:\n");
    for(int x=0; x<num_fac; x++){
        printf("%i ",s.vetorConsumoFac[x]);
    }

    printf("\nFO: %i\n",s.fo);
}