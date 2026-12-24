# Propagação de fogo em grade com autômato celular

Trabalho final de **Autômatos Celulares (14028)**, BSI/UFRPE, 2026.2
Autor: **Gabriel Sabino Pinho Leite**

📄 **[Ler o artigo (PDF)](artigo.pdf)** · 🤖 [Prompts de IA utilizados](PROMPTS.txt)

Como um incêndio passa de local a generalizado quando a floresta fica mais densa?

![Três regimes do incêndio](figs/fig1_snapshots.png)

## O modelo

Cada célula está **vazia**, tem uma **árvore**, está **em chamas** ou **queimada**.
Uma árvore pega fogo se tiver vizinha em chamas; a célula em chamas fica queimada no passo seguinte.

## Resultados

| Vizinhança | Grade | Limiar estimado | Referência |
|---|---|---|---|
| von Neumann (4) | 200 × 200 | 0,588 | 0,5927 |
| Moore (8) | 100 × 100 | 0,409 | 0,407 |

![Transição de percolação](figs/fig2_percolacao.png)

![Fração queimada e duração](figs/fig3_queimada_duracao.png)

![Comparação de vizinhanças](figs/fig4_vizinhanca.png)

## Como rodar

```bash
pip install -r requirements.txt
python forest_fire_ca.py
```

As figuras são salvas em `figs/`. A execução leva cerca de 1 minuto.
