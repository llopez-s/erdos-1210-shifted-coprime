# ¿Cuántos enteros pueden superar la suma de los recíprocos de los primos?

**Resultado parcial sobre el [problema 1210](https://erdosproblemaday.com/problem/1210).** La pregunta de Erdős sigue abierta. Esta guía explica el argumento del [manuscrito](paper.pdf) y dónde deja de funcionar.

## La pregunta

Fijamos $n$ y elegimos enteros positivos menores que $n$. Dos elegidos no pueden compartir ningún divisor primo. Cada uno aporta el inverso de su distancia a $n$. A la suma máxima la llamamos $M(n)$.

Por ejemplo, para $n=10$ se pueden elegir $9,8,7,5,1$. Las distancias son $1,2,3,5,9$ y la suma es $1+1/2+1/3+1/5+1/9$. Al elegir 9 se renuncia a 6 y 3. Al elegir 8 se renuncia a los demás pares.

[Erdős preguntó](https://users.renyi.hu/~p_erdos/1980-03.pdf#page=24) si basta sumar **una misma constante** a $\sum_{p<n}1/p$ para que el resultado sea al menos $M(n)$ para todo $n$. La letra $p$ siempre designa un primo.

## Qué se obtiene

El primer teorema acota la cantidad de enteros $3\le n\le X$ para los que $M(n)>0{,}999\log\log n$. Para $X$ suficientemente grande esa cantidad es, como máximo, una constante absoluta por $X^{19/20}$. La suma de los recíprocos de los primos hasta $n$ es $\log\log n+O(1)$. Por tanto, salvo a lo sumo $O(X^{19/20})$ enteros, se cumple la comparación de Erdős con constante cero.

Puede haber infinitas excepciones dentro de esa cota. Tampoco sabemos si la diferencia entre las dos sumas se mantiene acotada en ellas. La estimación es asintótica y no se da un umbral efectivo para usarla en cálculos pequeños.

El segundo teorema muestra que toda desviación relativa fija respecto del orden normal $e^{-\gamma}\log\log n$ tiene un número de excepciones $O_\eta(X^{1-\delta(\eta)})$, con $\delta(\eta)>0$. El tercero conecta los momentos de orden creciente en intervalos largos con un máximo finito sobre sistemas de residuos.

## Cómo funciona la prueba

1. **Agrupar por distancias.** Para $d=n-a$ en un bloque $H\le d<2H$, cada primo $p\le H/\log^2H$ divide a lo sumo uno de los elegidos. El peso total de esos elegidos es pequeño. Los demás evitan la clase $n$ módulo cada uno de esos primos.
2. **Contar con un cuadrado.** Una suma de divisores con pesos de Selberg vale uno en los supervivientes. Su cuadrado es no negativo también en los demás puntos. El margen para bajar de uno en el coeficiente principal procede de admitir divisores largos, con una restricción sobre sus factores primos pequeños.
3. **Separar dos modelos.** Si se elige una clase al azar para cada primo y se fijan las de los primos pequeños, se controla la fluctuación de la suma restante. En esta estimación se apartan casos raros en los que demasiados primos grandes coinciden sobre una sola distancia.
4. **Volver a los enteros.** Las clases de un mismo entero en el intervalo $X<n\le2X$ no son independientes. Se eleva a la potencia $m/2$ el polinomio centrado original, con todos sus términos. La separación entre frecuencias racionales permite comparar su media cuadrática con la del modelo independiente. El recorte del paso anterior queda fuera de esta transferencia.
5. **Sumar los errores.** Elegir un orden par $m$ distinto en cada escala hace que la probabilidad mala en los bloques centrales sea menor que $X^{-1/20}$ por un factor que aún permite sumarlos. Los bloques pequeños y grandes se acotan de manera determinista.

## Qué calculan los programas

[certificate.py](certificate.py) evalúa con enteros la suma inferior del lema 7. El cálculo usa dos algoritmos y comprueba la desigualdad estricta con $501/500$. [finite_checks.py](finite_checks.py) permite buscar errores en modelos pequeños. Las instrucciones de ejecución están en el [README](README.md).

El límite de la transferencia es concreto. Para el primer teorema necesitamos $H^{(499/200)m}\le X$. La estimación de la probabilidad excepcional que obtenemos con esos momentos queda muy por encima de $1/X$. Por eso el argumento no descarta que un entero del intervalo se comporte de forma excepcional.

Investigación dirigida por Lidia López Sanz. Matemáticas, texto y código generados con OpenAI Codex (GPT-6). La comprobación adversarial interna se hizo con IA. Se solicita revisión externa.
