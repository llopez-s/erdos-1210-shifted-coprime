# ¿Cuántos enteros pueden superar la suma de los recíprocos de los primos?

**Resultado parcial sobre el [problema 1210](https://erdosproblemaday.com/problem/1210).** La pregunta de Erdős sigue abierta. Esta guía explica el argumento del [manuscrito](paper.pdf) y dónde deja de funcionar.

## La pregunta

Fijamos $n$ y elegimos enteros positivos menores que $n$. Dos elegidos no pueden compartir ningún divisor primo. Cada uno aporta el inverso de su distancia a $n$. A la suma máxima la llamamos $M(n)$.

Por ejemplo, para $n=10$ se pueden elegir $9,8,7,5,1$. Las distancias son $1,2,3,5,9$ y la suma es $1+1/2+1/3+1/5+1/9$. Al elegir 9 se renuncia a 6 y 3. Al elegir 8 se renuncia a los demás pares.

[Erdős preguntó](https://users.renyi.hu/~p_erdos/1980-03.pdf#page=24) si basta sumar **una misma constante** a $\sum_{p<n}1/p$ para que el resultado sea al menos $M(n)$ para todo $n$. La letra $p$ siempre designa un primo.

## Cuántos enteros podrían superar la referencia

Para toda constante real fija $C$, la nueva cota es

$$
\#\{3\le n\le X\ :\ M(n)>\log\log n+C\}\le X^{3/4+o(1)}.
$$

La suma de los recíprocos de los primos menores que $n$ difiere de $\log\log n$ en una cantidad acotada. Así, incluso si pedimos que $M(n)$ no supere esa suma **sin margen adicional**, hasta $X$ puede haber a lo sumo $X^{3/4+o(1)}$ excepciones.

El exponente significa que, para cada $\varepsilon>0$, la cantidad de excepciones queda por debajo de $X^{3/4+\varepsilon}$ a partir de cierto umbral. La prueba no da un umbral numérico práctico. Incluso una sucesión infinita muy dispersa podría cumplir esta estimación y contener excesos sin cota. Ahí sigue abierta la pregunta de Erdős.

## De los residuos independientes a los enteros

Fijemos un primo $p$. Si dos distancias $d$ y $d'$ coinciden con $n$ módulo $p$, entonces $n-d$ y $n-d'$ comparten ese primo y no podemos elegir ambos. Cada primo impone una restricción de este tipo.

Dividimos las distancias en intervalos $H\le d<2H$. Para estimar cuántas sobreviven usamos una suma de criba que combina indicadores de congruencias. Primero elegimos un residuo al azar de forma independiente para cada primo. Restamos la media y calculamos cotas para momentos de orden par de la suma restante.

La idea que mejora la primera versión consiste en revelar un primo cada vez. Al fijar su residuo queda una progresión más corta, y en los términos afectados hay un factor primo menos que considerar. Si el primo es tan grande que la progresión solo puede contener un punto, se usa la pequeña probabilidad de que contenga alguno.

Para regresar a los enteros se aplica la criba grande a una potencia de esa suma centrada. Las frecuencias racionales distintas deben estar suficientemente separadas. Al nivel de la comparación con los primos, la estimación que usamos pide aproximadamente $H^{2m}\le X$ para controlar un momento de orden $m$. Esto limita la precisión posible.

## Por qué ninguna de las tres aproximaciones recupera el máximo con error acotado

[Eric Li](https://arxiv.org/abs/2606.17955v2) utilizó tres sumas que aquí llamamos $L,T,U$. En $T$ hemos contado el entero 1 con su peso exacto. Se cumple

$$
L(n)\le M(n)\le T(n)\le U(n)+O(1).
$$

- $L$ conserva una distancia $d$ si el menor factor primo de $n-d$ es mayor que $d$. Una distancia así se puede añadir a cualquier selección válida de distancias menores.
- $T$ toma la primera distancia que aparece con cada factor primo mínimo. Dos enteros con el mismo factor mínimo son incompatibles. Tener factores mínimos distintos tampoco garantiza que sean coprimos.
- $U$ usa un requisito más débil que $L$ a partir de $d=16$. Basta que el factor mínimo sea mayor que $d/(2\log d)$.

En la [segunda nota](gaps.pdf) construimos progresiones aritméticas en las que las tres diferencias $M-L$, $T-M$ y $U-T$ son grandes **a la vez**. Para todo $X$ suficientemente grande, cada diferencia supera $c\log\log\log X$ en un conjunto común de al menos $X\exp(-C\sqrt{\log X})$ enteros entre $X$ y $2X$, con constantes positivas absolutas $c,C$.

Para entender el paso central, consideremos dos distancias $d$ y $d+2q$ y hagamos que $q$ sea un primo que divide a los dos enteros correspondientes. Si es el menor factor de ambos, la segunda distancia se pierde al pasar de $U$ a $T$. Si el primero tiene un factor menor $p$, las dos distancias pueden ser las primeras apariciones de $p$ y $q$. En ese caso $T$ permite las dos, pero $M$ debe renunciar al menos a una. También hay que descontar lo que se recuperaría sustituyéndola por otra distancia.

La dificultad es repetir la operación sin que una elección destruya las anteriores. La nota estima cuántas parejas siguen disponibles tras excluir las interferencias. Después reparte las parejas válidas entre los dos usos y reserva los primeros primos para la diferencia $M-L$. Esta construcción separa las cotas auxiliares. No da contraejemplos a la desigualdad original.

## Qué ocurre hasta mil millones

La [nota de cálculo](finite/finite.pdf) determina la parte alta del exceso sobre la suma de los recíprocos de los primos. Entre 2 y mil millones el exceso vale 1 exactamente en 2, 3, 4 y 6. A partir de 7, dentro de ese intervalo, el máximo se alcanza solo en 204 y vale aproximadamente 0,969539. El segundo puesto corresponde a 10, con $61/63$.

Hay [53 valores](finite/ranked.txt) de $n$ entre 7 y mil millones con exceso mayor o igual que 0,9. El último es 7.644. Para comprobar que la lista está completa se necesita el [barrido entero](finite/README.md). En cada paso basta recordar el último número de cada grupo con el mismo menor divisor primo. Se obtiene así una cota superior. Cuando esa cota permite un exceso grande, el programa comprueba qué conjuntos se pueden usar a la vez. Acepta cada valor exacto al coincidir una selección de enteros coprimos con una cota superior racional.

## Qué se pierde si cada ventana usa un entero distinto

En el problema original todas las distancias se restan del mismo $n$. Una posibilidad sería agrupar distancias cercanas, resolver la elección de cada grupo y cobrar una vez por cada factor primo que se use. La [cuarta nota](local.pdf) muestra una dificultad precisa de este procedimiento.

Imaginemos que en cada grupo se permite desplazar un poco el entero de referencia, conservando sus residuos más pequeños. En ese caso podemos construir muestras que pasan las pruebas modulares de la criba y producen muchas elecciones coprimas. Al reunir todos los grupos, descartar los conflictos cuesta una cantidad acotada. Las pruebas locales tienen que cubrir esas muestras aunque los desplazamientos de dos grupos sean incompatibles entre sí.

La versión revisada registra solo qué posiciones sobreviven a los primeros primos. Así puede tratar ventanas mayores y exigir que varias ventanas usen el mismo desplazamiento. Para ventanas de longitud a lo sumo $(\log H)^a$ a distancia de orden $H$, la cota obtenida supera $\log\log n$ en una cantidad que crece sin límite si $0<a<(2-e^{-\gamma})/(1-e^{-\gamma})=3{,}280\ldots$, bajo las hipótesis del teorema 1. Para exponentes hasta uno basta aplicar el teorema con un exponente ligeramente mayor que uno.

La conclusión se refiere al coste de esas pruebas locales. Para refutar a Erdős habría que conseguir las elecciones con un único entero $n$.

## Cómo contrastarlo

El [repositorio](README.md) contiene los textos completos y los programas de comprobación. Estos trabajan con casos finitos, incluidas variantes deliberadamente incorrectas. Las estimaciones cuando $X$ tiende a infinito dependen de la demostración matemática.

Investigación dirigida por Lidia López Sanz. OpenAI Codex (GPT-6) desarrolló las matemáticas, los textos y el código. Otros agentes de IA realizaron revisiones adversariales internas. Quedan pendientes la revisión externa y la comprobación humana.
