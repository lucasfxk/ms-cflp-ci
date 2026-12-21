**Heurística Construtiva:**
- A gulosa não considerar o custo de abertura.
- A gulosa seleciona a melhor tripla <i, j, q>
- A gulosa seleciona randomicamente uma as melhores triplas <i, j, q>

**Heurística MineReduced:**
- Utilizar ou o conjunto de facilidades ou apenas as facilidades preferenciais

### Alternativas gerarVizinhoMineReduced():

- Escolhe a melhor tripla <i, j, q>
- Escolhe aleatoriamente um cliente do subconjunto do problema e escolhe a melhor facilidade para ele
- Considera o valor de abertura das facilidades zeradas da fase de desconexão?
- Considero uma aleatoriedade na fase de Reconexão? (ao selecionar a melhor facilidade com probabilidade).

### gerarVizinhoChangeSupplier():
- 



# IDEIAS
- Considerar um conjunto reduzido que está contido no conjunto do problema. Selecionar algumas facilidades e os clientes que são atingidos por essas facilidades e realizar iterativamente ruídos na solução inicial (Soluções vizinhas).