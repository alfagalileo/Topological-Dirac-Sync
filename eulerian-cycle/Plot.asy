import colormap;
import palette;
import animation;

usepackage("animate");
settings.tex="pdflatex";

settings.outformat = "pdf";
settings.render = 0;


// Devuelve un pen interpolado dentro de una paleta discreta
pen paletteMap(pen[] palette, real x, real xmin, real xmax)
{
  int N = palette.length;

  if(N == 0) return black;
  if(N == 1) return palette[0];

  // Normalización
  real t = (x - xmin)/(xmax - xmin);
  t = max(0, min(1, t));   // clamp

  // Escalar a índice continuo
  real s = t*(N-1);

  int i = floor(s);
  real frac = s - i;

  // Caso extremo superior
  if(i >= N-1)
      return palette[N-1];

  // Interpolación lineal entre colores vecinos
  return interp(palette[i], palette[i+1], frac);
}


real [][] read_data(string filename){
    file f = input(filename);
    real[][] data;
    real[] line;

    while( !eof(f) ){
        line = f.line();
        data.push( line );
    }

    return data;
}

struct LoopGraph {
    int N;
    real[][] nodes, edges;
    real r;

    void operator init( int N, real[][] nodes, real[][] edges, real r = 3.0 ){
        this.N = N;
        this.nodes = nodes;
        this.edges = edges;
        this.r = r;
    }

    void plot_state(picture pic, real[] state_nodes, real[] state_edges){
        real theta;
        pair[] coords;
        //pen[] cmap = CMRmap.palette();
        pen[] cmap = Rainbow(250);

        real vmin = 0.0;
        real vmax = 1.0;

        for(real[] node : this.nodes ){
            theta = 2*pi*node[0]/this.N;
            coords.push( (this.r*cos(theta), this.r*sin(theta)) );
        }

        //dibujar links
        int k = 0;
        for(real[] edge : this.edges ){
            draw(
                pic,
                coords[(int)(edge[0]-1)] -- coords[(int)(edge[1]-1)],
                linewidth(4.0)+paletteMap(cmap, state_edges[k], vmin, vmax)
            );
            ++k;
        }

        //dibujar nodos
        int k = 0;
        for(real[] node : this.nodes ){
            dot( pic, ( coords[k].x, coords[k].y ), linewidth(15)+paletteMap(cmap, state_nodes[k], vmin, vmax) );
            ++k;
        }
    }
}

real[][] nodes = read_data("nodes_idx.csv");
real[][] edges = read_data("edges_idx.csv");
real[][] state_nodes = transpose( read_data("dyn_nodes.csv") );
real[][] state_edges = transpose( read_data("dyn_edges.csv") );

/*
int i = 0;
LoopGraph lg = LoopGraph( 9, nodes, edges, 4.0 );

picture pic;
size(pic, 8cm, 8cm, IgnoreAspect );

lg.plot_state(
    pic,
    state_nodes[i],
    state_edges[i]
);

label(pic,"$t = "+string(i)+"$", (0,0,2.5), p = fontsize(18));
add( currentpicture, pic.fit(10cm, 10cm), (0,0), E );
*/


animation anim;

for( int i = 0; i < state_nodes.length; ++i ){
    picture pic;
    size(pic, 8cm, 8cm, IgnoreAspect );

    save();
    lg.plot_state(
        pic,
        state_nodes[i],
        state_edges[i]
    );

    label(pic,"$t = "+string(i)+"$", (0,0,2.5), p = fontsize(18));
    add( currentpicture, pic.fit(10cm, 10cm), (0,0), E );

    anim.add( currentpicture );
    restore();
}

label( anim.pdf(BBox(0.25cm), delay=250, "controls", multipage=true) );
