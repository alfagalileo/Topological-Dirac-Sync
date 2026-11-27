import three;
import palette;
import colormap;
import animation;

usepackage("animate");
settings.tex="pdflatex";

settings.outformat = "pdf";
settings.render = 4;
currentprojection = orthographic(10, -5, 4);
currentlight = light( 0, 20, 40 );

int NX = 16;
int NY = 8;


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


real[][] read_data( string filename ){
    file f = input(filename);
    real[][] data;
    real[] line;

    while( !eof(f) ){
        line = f.line();
        data.push( line );
    }

    return data;
}

struct TorusComplex {
    int NX, NY;
    real[][] nodes, edges, faces;
    real R, r;

    void operator init(
        int NX, int NY, real[][] nodes, real[][] edges, real[][] faces,
        real R = 3.0, real r = 1.0
    ){
        this.NX = NX;
        this.NY = NY;

        this.nodes = nodes;
        this.edges = edges;
        this.faces = faces;

        this.R = R;
        this.r = r;
    }

    void plot_state_on_torus( picture pic, real[] state_nodes, real[] state_edges, real[] state_faces ){
        real theta, phi,x, y, z;
        real R = this.R;
        real r = this.r;
        triple[] coords;

        //pen[] cmap = CMRmap.palette();
        pen[] cmap = inferno.palette();
        real vmin = 0.0;
        real vmax = 1.0;

        // dibujar nodos
        int k = 0;
        for( real[] node : this.nodes ) {
            phi = 2*pi*node[0] / this.NX;
            theta = 2*pi*node[1] / this.NY;
            x = ( R + r*cos(theta) )*cos(phi);
            y = ( R + r*cos(theta) )*sin(phi);
            z = r*sin(theta);
            coords.push( (x,y,z) );

            dot( pic, (x,y,z), linewidth(6)+paletteMap(cmap, state_nodes[k], vmin, vmax) );
            ++k;
        }

        // dibujar links
        k = 0;
        for( real[] edge : this.edges ) {
            draw(
                pic,
                coords[(int)(edge[0]-1)] -- coords[(int)(edge[1]-1)],
                linewidth(1.5)+paletteMap(cmap, state_edges[k], vmin, vmax)
            );
            ++k;
        }

        surface s;
        real ii, jj;
        int n00, n10, n11, n01;

        for( int i = 0; i < this.NX*this.NY; ++i ){
            ii = i % this.NX;
            jj = (int)(i / this.NX);

            n00 = (int)( ii%this.NX + ( jj%this.NY )*this.NX );
            n10 = (int)( (ii+1)%this.NX + ( jj%this.NY )*this.NX );
            n11 = (int)( (ii+1)%this.NX + ( (jj+1)%this.NY )*this.NX );
            n01 = (int)( ii%this.NX + ( (jj + 1)%this.NY )*this.NX );

            s = surface( coords[n00]--coords[n10]--coords[n11]--coords[n01]-- cycle );
            draw( pic, s, linewidth(1.5) + paletteMap(cmap, state_faces[i], vmin, vmax) );
        }

    }
}

real[][] nodes = read_data("nodes_idx.csv");
real[][] edges = read_data("edges_idx.csv");
real[][] faces = read_data("faces_idx.csv");
real[][] state_nodes = transpose( read_data("dyn_nodes.csv") );
real[][] state_edges = transpose( read_data("dyn_edges.csv") );
real[][] state_faces = transpose( read_data("dyn_faces.csv") );

TorusComplex tc = TorusComplex( NX, NY, nodes, edges, faces, 3.0, 1.0 );

animation anim;

for( int i = 0; i < state_nodes.length; ++i ){
    picture pic;
    size(pic, 10cm);

    save();
    tc.plot_state_on_torus(
        pic,
        state_nodes[i],
        state_edges[i],
        state_faces[i]
    );

    label(pic,"$t = "+string(i)+"$", (0,0,2.5));
    add( currentpicture, pic.fit(10cm, 10cm), (0,0), E );

    anim.add( currentpicture );
    restore();
}

label( anim.pdf(BBox(0.25cm), delay=250, "controls", multipage=true) );
