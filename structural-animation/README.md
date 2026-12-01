# Tarea 3 Estructural

Script en Python para generar una animacion sencilla de cambios
conformacionales a partir de estructuras PDB/cadena de una misma proteina.

La animacion es una aproximacion visual. Cada frame representa una estructura
experimental o una interpolacion lineal simple entre conformaciones alejadas.

## Entorno

Activar el entorno Conda:

```bash
conda activate tarea3_estructural
```

Directorio del proyecto:

```bash
cd /home/roblezno/Documents/Bioinformatica/Bioinfo_Estructural/tarea3_estructural
```

## Uso Basico

Con lista manual de estructuras:

```bash
python tarea3_protein_animation.py \
  --pdbs 1AKE:A 2ECK:A 4AKE:A \
  --order nearest \
  --interpolate \
  --output output
```

Con renderizado automatico:

```bash
python tarea3_protein_animation.py \
  --pdbs 1AKE:A 2ECK:A 4AKE:A \
  --order nearest \
  --interpolate \
  --render \
  --output output
```

## Entrada Desde Archivo

Crear un archivo de texto, por ejemplo `pdb_list.txt`:

```text
1AKE:A
2ECK:A
4AKE:A
```

Ejecutar:

```bash
python tarea3_protein_animation.py \
  --pdb-file pdb_list.txt \
  --order nearest \
  --interpolate \
  --output output
```

## Busqueda Automatica en RCSB

Buscar estructuras similares a una cadena de consulta:

```bash
python tarea3_protein_animation.py \
  --query 1AKE:A \
  --auto-search \
  --max-hits 10 \
  --identity-min 90 \
  --order nearest \
  --interpolate \
  --output output_auto
```

`--identity-min` acepta `90` o `0.90`.

## Representaciones de PyMOL

La opcion `--representation` controla como se renderiza la proteina:

```bash
--representation cartoon
--representation spheres
--representation sticks
```

Ejemplo cartoon:

```bash
python tarea3_protein_animation.py \
  --pdbs 1AKE:A 2ECK:A 4AKE:A \
  --order nearest \
  --interpolate \
  --representation cartoon \
  --render \
  --output output_cartoon
```

Ejemplo spheres:

```bash
python tarea3_protein_animation.py \
  --pdbs 1AKE:A 2ECK:A 4AKE:A \
  --order nearest \
  --interpolate \
  --representation spheres \
  --render \
  --output output_spheres
```

## Opciones Importantes

- `--pdbs`: lista manual de estructuras en formato `PDB:CADENA`.
- `--pdb-file`: archivo con una estructura por linea.
- `--query`: estructura de referencia para busqueda automatica.
- `--auto-search`: activa la busqueda por secuencia en RCSB.
- `--max-hits`: maximo numero de resultados de RCSB.
- `--identity-min`: identidad minima de secuencia.
- `--order`: metodo de ordenacion (`input`, `rmsd`, `nearest`).
- `--interpolate`: activa interpolacion lineal simple.
- `--rmsd-threshold`: RMSD minimo para insertar interpolaciones.
- `--interpolation-steps`: frames interpolados entre conformaciones lejanas.
- `--representation`: visualizacion PyMOL (`cartoon`, `spheres`, `sticks`).
- `--render`: ejecuta PyMOL y ffmpeg para crear el MP4.

## Salidas

En el directorio indicado con `--output` se generan:

- `animation_models.pdb`: PDB multimodelo con todos los frames.
- `movie.pml`: script de PyMOL para renderizar frames.
- `frames/`: imagenes PNG generadas por PyMOL si se usa `--render`.
- `animation.mp4`: video final si se usa `--render`.
- `selected_structures.tsv`: estructuras y secuencias usadas.
- `rmsd_matrix.tsv`: matriz de RMSD.
- `frame_order.tsv`: orden final de conformaciones originales.
- `frames.tsv`: lista de frames finales.
- `summary.txt`: resumen de la ejecucion.

## Render Manual

Si no se usa `--render`, se puede renderizar despues:

```bash
pymol -cq output/movie.pml
```

Y crear el video:

```bash
ffmpeg -y -framerate 8 \
  -i output/frames/frame_%04d.png \
  -vf 'scale=trunc(iw/2)*2:trunc(ih/2)*2' \
  -pix_fmt yuv420p \
  output/animation.mp4
```

## Nota Sobre la Interpolacion

La interpolacion no representa una dinamica molecular real. Solo calcula
posiciones intermedias por interpolacion lineal para suavizar visualmente el
paso entre dos conformaciones alejadas.

## Documentacion Detallada

La explicacion completa del codigo esta en:

```text
guia_codigo.qmd
```
