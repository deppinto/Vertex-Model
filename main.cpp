// Minimal vertex-model scaffold for epithelial monolayer stretching
// Implements:
//  - 2D polygonal cells on a small hexagonal patch
//  - overdamped relaxation from an energy
//  - heuristic T1 handling when an edge becomes short
//  - heuristic T4 handling when edge stress exceeds a threshold

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>
#include <fstream>
#include <string>

struct Vec2 {
    double x = 0.0;
    double y = 0.0;
};

static Vec2 operator+(const Vec2& a, const Vec2& b) { return {a.x + b.x, a.y + b.y}; }
static Vec2 operator-(const Vec2& a, const Vec2& b) { return {a.x - b.x, a.y - b.y}; }
static Vec2 operator*(const Vec2& a, double s) { return {a.x * s, a.y * s}; }
static Vec2 operator*(double s, const Vec2& a) { return {a.x * s, a.y * s}; }
static Vec2 operator/(const Vec2& a, double s) { return {a.x / s, a.y / s}; }
static Vec2& operator+=(Vec2& a, const Vec2& b) { a.x += b.x; a.y += b.y; return a; }
static Vec2& operator-=(Vec2& a, const Vec2& b) { a.x -= b.x; a.y -= b.y; return a; }

static double dot(const Vec2& a, const Vec2& b) { return a.x * b.x + a.y * b.y; }
static double norm2(const Vec2& a) { return dot(a, a); }
static double norm(const Vec2& a) { return std::sqrt(norm2(a)); }
static Vec2 perp(const Vec2& a) { return {-a.y, a.x}; }
static Vec2 unit(const Vec2& a) {
    const double n = norm(a);
    if (n < 1e-14) return {0.0, 0.0};
    return a / n;
}
static Vec2 safe_unit(const Vec2& v) {
    double n = norm(v);
    if (n < 1e-8) return {0.0, 0.0};
    return v / n;
}


struct Vertex {
    Vec2 p;
    int he;        // one outgoing half-edge
    bool fixed;
};


struct HalfEdge {
    int v;       // origin vertex
    int twin;    // opposite half-edge
    int next;    // next half-edge in cell
    int prev;    // previous half-edge
    int face;    // cell id
    bool boundary; // variable to create boundary
};

struct Face {
    int he;        // one half-edge on this face
    double A;
    double P;
};

struct Cell {
    std::vector<int> v;
    double A;
    double P;
};

struct Model {
    std::vector<Vertex> vertices;
    std::vector<Face> faces;
    std::vector<Cell> cells;
    std::vector<HalfEdge> halfEdges;
    std::vector<int> leftBoundary;
    std::vector<int> rightBoundary;
    std::vector<double> leftBoundaryX0;
    std::vector<double> rightBoundaryX0;
    int topoEpoch = 0;
    std::vector<int> cellTopoStamp;
    double xmin0, xmax0, xmid0, width0;  // initial positions


    double A0 = 2.59808;
    double P0 = 6.0;
    double Gamma = 1.0;
    double Lambda = -6.;
    double scr = 3.0;     // critical stress for T4
    double lT1 = 0.18;    // T1 length threshold
    double dt = 0.02;
    double relax_tol = 1e-5;
    int max_relax_iters = 200;


    int countT1 = 0;
    int countT4 = 0;
    bool stop = false;


int addVertex(const Vec2& p, int he, bool fixed = false) {
    vertices.push_back(Vertex{p, he, fixed});
    return static_cast<int>(vertices.size() - 1);
}


void cacheBoundaries() {
    leftBoundary.clear();
    rightBoundary.clear();
    leftBoundaryX0.clear();
    rightBoundaryX0.clear();


    for (auto& v : vertices) {
        v.fixed = false;
    }

    // Midline used to decide left vs right
    const double xmid = 0.5 * (xmin0 + xmax0);

    // Tolerances for classifying "mostly horizontal" normals
    const double normalTol = 0.9;   // |n.x| > 0.8 means normal points mostly along x

    std::vector<char> isLeft(vertices.size(), 0);
    std::vector<char> isRight(vertices.size(), 0);

    for (int he = 0; he < (int)halfEdges.size(); ++he) {
        if (!halfEdges[he].boundary) continue;

        // Boundary half-edges do not have next/prev, so use their twin interior edge
        int twin = halfEdges[he].twin;
        if (twin < 0 || twin >= (int)halfEdges.size()) continue;
        if (halfEdges[twin].boundary) continue;

        // Use the interior half-edge geometry to get the boundary edge endpoints
        int a = halfEdges[twin].v;
        int b = halfEdges[halfEdges[twin].next].v;

        Vec2 e = vertices[b].p - vertices[a].p;
        Vec2 n = safe_unit(perp(e));   // one of the two normals

        // We only want edges whose normal points mostly along x
        if (std::abs(n.x) < normalTol) continue;

        double mx = 0.5 * (vertices[a].p.x + vertices[b].p.x);

        if (n.x < 0) {
            isLeft[a] = 1;
            isLeft[b] = 1;
        } else {
            isRight[a] = 1;
            isRight[b] = 1;
        }
    }

    for (int i = 0; i < (int)vertices.size(); ++i) {
        if (isLeft[i]) {
            leftBoundary.push_back(i);
	    leftBoundaryX0.push_back(vertices[i].p.x);
            vertices[i].fixed = true;
        }
        if (isRight[i]) {
            rightBoundary.push_back(i);
	    rightBoundaryX0.push_back(vertices[i].p.x);
            vertices[i].fixed = true;
        }
    }

    // --- recompute xmin0 / xmax0 from THESE boundaries ---
    xmin0 = std::numeric_limits<double>::max();
    xmax0 = -std::numeric_limits<double>::max();

    for (int i : leftBoundary)
        xmin0 = std::min(xmin0, vertices[i].p.x);

    for (int i : rightBoundary)
        xmax0 = std::max(xmax0, vertices[i].p.x);

    xmid0 = 0.5 * (xmin0 + xmax0);
    width0 = xmax0 - xmin0;
}


void buildHalfEdges() {
    halfEdges.clear();
    faces.resize(cells.size());

    // map directed edge (a→b) → half-edge index
    std::unordered_map<long long, int> edgeMap;

    auto key = [](int a, int b) {
        return (static_cast<long long>(a) << 32) | b;
    };

    for (int ci = 0; ci < (int)cells.size(); ++ci) {
        const auto& c = cells[ci];
        int n = c.v.size();

        std::vector<int> hes(n);

        // --- create half-edges ---
        for (int i = 0; i < n; ++i) {
            HalfEdge he;
            he.v = c.v[i];
            he.face = ci;
            he.twin = -1;
            he.next = -1;
            he.prev = -1;
            he.boundary = false;

            hes[i] = (int)halfEdges.size();
            halfEdges.push_back(he);
        }

        // --- link next/prev ---
        for (int i = 0; i < n; ++i) {
            int he = hes[i];
            int he_next = hes[(i + 1) % n];
            int he_prev = hes[(i - 1 + n) % n];

            halfEdges[he].next = he_next;
            halfEdges[he].prev = he_prev;
        }

        // --- assign twins ---
        for (int i = 0; i < n; ++i) {
            int he = hes[i];

            int a = halfEdges[he].v;
            int b = halfEdges[halfEdges[he].next].v;

            long long k_fwd = key(a, b);
            long long k_rev = key(b, a);

            auto it = edgeMap.find(k_rev);

            if (it != edgeMap.end()) {
                int twin = it->second;

                halfEdges[he].twin = twin;
                halfEdges[twin].twin = he;

                edgeMap.erase(it); // matched pair
            } else {
                edgeMap[k_fwd] = he;
            }
        }

        // --- assign representative half-edge for face ---
        faces[ci].he = hes[0];

        // --- assign one outgoing half-edge per vertex ---
        for (int i = 0; i < n; ++i) {
            int v = c.v[i];
            vertices[v].he = hes[i];
        }
    }

    // --- remaining edges are boundary edges ---
    for (auto& kv : edgeMap) {
        int he = kv.second;
        halfEdges[he].twin = halfEdges.size(); // explicit boundary
				 
        HalfEdge hb;
        hb.v = halfEdges[halfEdges[he].next].v;
        hb.face = -1;
        hb.twin = he;
        hb.next = -1;
        hb.prev = -1;
        hb.boundary = true;
        halfEdges.push_back(hb);
    }
}


void initialize() {
    buildHalfEdges();
    cacheBoundaries();
    cellTopoStamp.assign(faces.size(), -1);
    for (int f = 0; f < (int)faces.size(); ++f)computeFaceGeometry(f);
}


void computeFaceGeometry(int f) {
    int start = faces[f].he;
    int he = start;

    double A = 0.0;
    double P = 0.0;

    do {
        int v0 = halfEdges[he].v;
        int v1 = halfEdges[halfEdges[he].next].v;

        const Vec2& p = vertices[v0].p;
        const Vec2& q = vertices[v1].p;

        A += p.x * q.y - q.x * p.y;
        P += norm(q - p);

        he = halfEdges[he].next;

        if (he < 0 || he >= halfEdges.size()) {
            std::cout << "Broken face loop\n";
            exit(1);
        }

    } while (he != start);

    faces[f].A = 0.5 * A;
    faces[f].P = P;

    if (!std::isfinite(A) || !std::isfinite(P)) {
        std::cout << "NaN geometry: "<<f<<" "<< A <<" "<< P <<"\n";
        exit(1);
    }
}


double energy() const {
    double U = 0.0;

    for (int f = 0; f < faces.size(); ++f) {
        const auto& face = faces[f];

        double dA = face.A - A0;
        double dP = face.P - P0;

        U += 0.5 * dA * dA + 0.5 * Gamma * dP * dP;
    }

    return U;
}


std::vector<Vec2> forcesAnalyticalFast() {
    std::vector<Vec2> F(vertices.size(), {0,0});

    for (int f = 0; f < faces.size(); ++f) {

        computeFaceGeometry(f);

        double dA = faces[f].A - A0;
        double dP = faces[f].P - P0;

        int start = faces[f].he;
        int he = start;

        do {
            int i = halfEdges[he].v;
            int he_prev = halfEdges[he].prev;
            int he_next = halfEdges[he].next;

            int im = halfEdges[he_prev].v;
            int ip = halfEdges[he_next].v;

            const Vec2& pi  = vertices[i].p;
            const Vec2& pim = vertices[im].p;
            const Vec2& pip = vertices[ip].p;

            Vec2 gradA = 0.5 * (perp(pip) - perp(pim));

            Vec2 e1 = pi - pim;
            Vec2 e2 = pi - pip;

            Vec2 gradP = safe_unit(e1) + safe_unit(e2);

            if (!vertices[i].fixed) {
		F[i] += gradA * dA - gradP * (Gamma * dP);
            }

            he = halfEdges[he].next;

        } while (he != start);
    }

    return F;
}


void pinBoundaries(double strain) {
    const double halfNewWidth = 0.5 * width0 * (1.0 + strain);
    const double leftTargetX  = xmid0 - halfNewWidth;
    const double rightTargetX = xmid0 + halfNewWidth;

    const double leftShift  = leftTargetX  - xmin0;
    const double rightShift = rightTargetX - xmax0;

    for (std::size_t k = 0; k < leftBoundary.size(); ++k) {
        int i = leftBoundary[k];
        vertices[i].p.x = leftBoundaryX0[k] + leftShift;
    }

    for (std::size_t k = 0; k < rightBoundary.size(); ++k) {
        int i = rightBoundary[k];
        vertices[i].p.x = rightBoundaryX0[k] + rightShift;
    }
}


bool tryT1() {
    const double eps = 1e-6;

    for (int he_ab = 0; he_ab < (int)halfEdges.size(); ++he_ab) {
	if(halfEdges[he_ab].boundary==true)continue;

	int shared_cells = 4;
        int a = halfEdges[he_ab].v;
        int b = halfEdges[halfEdges[he_ab].next].v;

        double L = norm(vertices[b].p - vertices[a].p);
        if (L >= lT1) continue;
        if (vertices[a].fixed || vertices[b].fixed) continue;

        // --- collect local neighborhood ---
        int he_ba = halfEdges[he_ab].twin;
        int he_bc = halfEdges[he_ab].next;
        int he_ca = halfEdges[he_ab].prev;
        int f1 = halfEdges[he_ab].face;


        int he_ad = halfEdges[he_ba].next;
        int he_db = halfEdges[he_ba].prev;
        int f2 = halfEdges[he_ba].face;
	if(f2<0)shared_cells-=1;


	int he_af = halfEdges[he_ca].twin;
	int he_fa = halfEdges[he_af].prev;
        int f3 = halfEdges[he_af].face;
	if(f3<0)shared_cells-=1;


	int he_gb = halfEdges[he_bc].twin;
	int he_bg = halfEdges[he_gb].next;
	int f4 = halfEdges[he_gb].face;
	if(f4<0)shared_cells-=1;


	if(shared_cells<3)continue;
	std::vector<int> touched = {f1, f2, f3, f4};
	std::sort(touched.begin(), touched.end());
	touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
	touched.erase(std::remove_if(touched.begin(), touched.end(),[](int f){ return f < 0; }), touched.end());
	bool blocked = false;
	for (int f : touched) {
	    if (cellUsedThisEpoch(f)) {
        	blocked = true;
	        break;
	    }
	}
	if (blocked) continue;


        // --- rewire connectivity ---
	// Face f1
        halfEdges[he_ca].next = he_bc;
        halfEdges[he_bc].prev = he_ca;
        halfEdges[he_bc].v = a;
        if(faces[f1].he == he_ab)faces[f1].he = he_bc;
        vertices[a].he = he_ab;
        vertices[b].he = he_ba;


        // Face f2 
	if(f2>=0){
        	halfEdges[he_db].next = he_ad;
        	halfEdges[he_ad].prev = he_db;
        	halfEdges[he_ad].v = b;
        	if(faces[f2].he == he_ba)faces[f2].he = he_db;
	}
	else{
        	halfEdges[he_ba].boundary = false;
	}


        // Face f3 
	if(f3>=0){
        	halfEdges[he_fa].next = he_ba;
        	halfEdges[he_af].prev = he_ba;
        	halfEdges[he_ba].next = he_af;
        	halfEdges[he_ba].prev = he_fa;
        	halfEdges[he_ba].face = f3;
	}
	else{
        	vertices[b].he = he_bg;
        	halfEdges[he_ba].boundary = true;
        	halfEdges[he_ba].face = -1;
        	halfEdges[he_ba].prev = -1;
        	halfEdges[he_ba].next = -1;
	}


        // Face f4 
	if(f4>=0){
        	halfEdges[he_gb].next = he_ab;
        	halfEdges[he_bg].prev = he_ab;
        	halfEdges[he_ab].next = he_bg;
        	halfEdges[he_ab].prev = he_gb;
        	halfEdges[he_ab].face = f4;
	}
	else{
        	vertices[a].he = he_bc;
        	halfEdges[he_ab].boundary = true;
        	halfEdges[he_ab].face = -1;
        	halfEdges[he_ab].prev = -1;
        	halfEdges[he_ab].next = -1;
	}


        // --- geometric separation (stability) ---
	// guarantee always CCW rotation of the perp vector
        Vec2 pa = vertices[a].p;
        Vec2 pb = vertices[b].p;
        Vec2 mid = (pa + pb) * 0.5;
        Vec2 n = unit(perp(pb - pa));

        vertices[a].p = mid + n * 0.05;
        vertices[b].p = mid - n * 0.05;

        ++countT1;
	markCellsThisEpoch(touched);

        /*if (!checkHalfEdges()) {
            std::cout << "Topology broken\n";
	    std::cout << he_ab <<" "<< he_ba << " "<< he_ca << " "<< he_bc<<" "<<he_db<<" "<<he_ad<<" "<<he_gb<<" "<<he_bg<<" "<<he_fa<<" "<<he_af<<" | "<<f1<<" "<<f2<<" "<<f3<<" "<<f4<<  " \n";
            exit(1);
        }*/

        //return true;
    }

    return false;
}


bool checkHalfEdges() {
    for (int i = 0; i < halfEdges.size(); ++i) {
	if(halfEdges[i].boundary==true)continue;
        int next = halfEdges[i].next;
        int prev = halfEdges[i].prev;

        if (next < 0 || prev < 0) {std::cout<<"here1: "<< i <<" "<<next<<" "<<prev <<std::endl; return false;}
        if (halfEdges[next].prev != i) {std::cout<<"here2: "<< i<<" "<<next<<" "<<halfEdges[next].prev <<std::endl;return false;}
        if (halfEdges[prev].next != i) {std::cout<<"here3: "<< i <<std::endl;return false;}
    }
    return true;
}


bool tryT4() {
    const double eps = 1e-6;
    int he_size = (int)halfEdges.size();

    for (int he_ab = 0; he_ab < he_size; ++he_ab) {
	if(halfEdges[he_ab].boundary==true)continue;

        int a = halfEdges[he_ab].v;
        int b = halfEdges[halfEdges[he_ab].next].v;

        const Vec2 dd = vertices[b].p - vertices[a].p;
        double L = norm(dd);
        //if (L < eps) continue;
        //if (vertices[a].fixed || vertices[b].fixed) continue;

        // --- collect local neighborhood ---
        int he_ba = halfEdges[he_ab].twin;
        int he_bc = halfEdges[he_ab].next;
        int he_ca = halfEdges[he_ab].prev;
        int f1 = halfEdges[he_ab].face;


        int he_ad = halfEdges[he_ba].next;
        int he_db = halfEdges[he_ba].prev;
        int f2 = halfEdges[he_ba].face;
	if(f2<0)continue;


    	double p1 = - 1. * (faces[f1].A - A0);
    	double p2 = - 1. * (faces[f2].A - A0);
        const Vec2 n = unit(perp(dd));
        // A minimal edge stress proxy from the traction-like line energy contribution.
        //const double sigma = std::abs(Lambda) / L;
        const double sigma = std::abs(p1 - p2);
        if (sigma <= scr) continue;


	int he_af = halfEdges[he_ca].twin;
	int he_fa = halfEdges[he_af].prev;
        int f3 = halfEdges[he_af].face;

	int he_gb = halfEdges[he_bc].twin;
	int he_bg = halfEdges[he_gb].next;
	int f4 = halfEdges[he_gb].face;

	std::vector<int> touched = {f1, f2, f3, f4};
	std::sort(touched.begin(), touched.end());
	touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
	touched.erase(std::remove_if(touched.begin(), touched.end(),[](int f){ return f < 0; }), touched.end());
	bool blocked = false;
	for (int f : touched) {
	    if (cellUsedThisEpoch(f)) {
        	blocked = true;
	        break;
	    }
	}
	if (blocked) continue;


        const int d = addVertex(vertices[a].p + n * 0.05, he_ad, vertices[a].fixed);
        const int c = addVertex(vertices[b].p + n * 0.05, he_ba, vertices[b].fixed);

        // --- rewire connectivity ---
	//general boundary edge
        HalfEdge hb;
        hb.v = -1;
        hb.face = -1;
        hb.twin = -1;
        hb.next = -1;
        hb.prev = -1;
        hb.boundary = true;


	// Face f1
	int new_he = halfEdges.size();
        halfEdges.push_back(hb);
        halfEdges[he_ab].twin = new_he;
        halfEdges[new_he].v = halfEdges[he_bc].v;
        halfEdges[new_he].twin = he_ab;


        // Face f2 
	new_he = halfEdges.size();
        halfEdges.push_back(hb);
        halfEdges[he_ba].twin = new_he;
        halfEdges[he_ba].v = c;
        halfEdges[he_ad].v = d;
        halfEdges[new_he].v = d;
        halfEdges[new_he].twin = he_ba;


        // Face f3 
	if(f3>=0){
		new_he = halfEdges.size();
	        halfEdges.push_back(hb);
		int new_heb = halfEdges.size();
	        halfEdges.push_back(hb);

        	halfEdges[new_he].twin = new_heb;
        	halfEdges[new_heb].twin = new_he;
        	halfEdges[new_heb].v = a;

        	halfEdges[new_he].boundary = false;
        	halfEdges[new_he].next = he_af;
        	halfEdges[he_af].prev = new_he;
        	halfEdges[new_he].prev = he_fa;
        	halfEdges[he_fa].next = new_he;
        	halfEdges[new_he].face = f3;
        	halfEdges[new_he].v = d;
	}



        // Face f4 
	if(f4>=0){
		new_he = halfEdges.size();
	        halfEdges.push_back(hb);
		int new_heb = halfEdges.size();
	        halfEdges.push_back(hb);

        	halfEdges[new_he].twin = new_heb;
        	halfEdges[new_heb].twin = new_he;
        	halfEdges[new_heb].v = c;

        	halfEdges[new_he].boundary = false;
        	halfEdges[new_he].next = he_bg;
        	halfEdges[he_bg].prev = new_he;
        	halfEdges[new_he].prev = he_gb;
        	halfEdges[he_gb].next = new_he;
        	halfEdges[new_he].face = f4;
        	halfEdges[new_he].v = b;
	}
	else{
        	halfEdges[he_bg].v = c;
	}


        ++countT4;
	markCellsThisEpoch(touched);

        /*if (!checkHalfEdges()) {
            std::cout << "Topology broken\n";
	    std::cout << he_ab <<" "<< he_ba << " "<< he_ca << " "<< he_bc<<" "<<he_db<<" "<<he_ad<<" "<<he_gb<<" "<<he_bg<<" "<<he_fa<<" "<<he_af<<" | "<<f1<<" "<<f2<<" "<<f3<<" "<<f4<<  " \n";
            exit(1);
        }*/

        //return true;
    }

    return false;
}


    void relaxToEquilibrium(double strain) {
	++topoEpoch;

        for (int it = 0; it < max_relax_iters; ++it) {
            if(stop==true)break;

            //if(strain<6e-4)pinBoundaries(strain);
            pinBoundaries(strain);
	    auto F = forcesAnalyticalFast();


            /*double maxF = 0.0;
            for (std::size_t i = 0; i < vertices.size(); ++i) {
                if (vertices[i].fixed) continue;
                maxF = std::max(maxF, norm(F[i]));
            }
            if (maxF < relax_tol) break;
	    std::cout<<maxF<<std::endl;*/



            for (std::size_t i = 0; i < vertices.size(); ++i) {
                if (vertices[i].fixed) continue;
                vertices[i].p += F[i] * dt;
            }

            tryT4();
            tryT1();
        }
    }


bool cellUsedThisEpoch(int f) const {
    return f >= 0 && cellTopoStamp[f] == topoEpoch;
}

void markCellsThisEpoch(const std::vector<int>& cells) {
    for (int f : cells) {
        if (f >= 0) cellTopoStamp[f] = topoEpoch;
    }
}

};


// Hexagonal patch using axial coordinates. Neighboring hexes share vertices after coordinate dedup.
static Model buildHexPatch(int nq, int nr, double radius = 1.0) {
    Model m;
    m.A0 = 3.0 * std::sqrt(3.0) * 0.5 * radius * radius; // area of a regular hexagon

    auto key = [](double x, double y) {
        const double s = 1e6;
        const long long ix = static_cast<long long>(std::llround(x * s));
        const long long iy = static_cast<long long>(std::llround(y * s));
        return std::make_pair(ix, iy);
    };

    struct PairHash {
        std::size_t operator()(const std::pair<long long, long long>& p) const noexcept {
            return (static_cast<std::size_t>(p.first) << 32) ^ static_cast<std::size_t>(p.second);
        }
    };

    std::unordered_map<std::pair<long long, long long>, int, PairHash> vmap;

    auto getVertex = [&](double x, double y) {
        auto k = key(x, y);
        auto it = vmap.find(k);
        if (it != vmap.end()) return it->second;
        int id = m.addVertex({x, y}, false);
        vmap[k] = id;
        return id;
    };

    // Pointy-top axial coordinates to pixel coordinates.
    for (int r = 0; r < nr; ++r) {
        for (int q = 0; q < nq; ++q) {
            //hexagonal pointy top
	    const double cx = radius * std::sqrt(3.0) * (q + 0.5 * (r % 2));
	    const double cy = radius * 1.5 * r;

	    //honeycomb
	    //const double cy = radius * std::sqrt(3.0) * (r + 0.5 * q);
	    

	    //hexagonal flat top
	    //const double cx = radius * 1.5 * q;
	    //const double cy = radius * std::sqrt(3.0) * (r + 0.5 * (q % 2));
            std::vector<int> vs;
            vs.reserve(6);
            for (int k = 0; k < 6; ++k) {
                const double ang = M_PI / 6.0 + k * M_PI / 3.0; //hexagonal pointy top
		//const double ang = k * M_PI / 3.0;  // 0, 60, 120, ...hexagonal flat top
                const double x = cx + radius * std::cos(ang);
                const double y = cy + radius * std::sin(ang);
                vs.push_back(getVertex(x, y));
            }
            m.cells.push_back(Cell{vs});
        }
    }

    return m;
}



void writeFrame(const Model& m, const std::string& filename, int step) {
    std::ofstream out(filename);
    if (!out) return;

    out << "step " << step << "\n";
    out << "energy " << m.energy() << "\n";

    // --- vertices ---
    out << "nverts " << m.vertices.size() << "\n";
    for (const auto& v : m.vertices) {
        out << "v " << v.p.x << " " << v.p.y << " " << (v.fixed ? 1 : 0) << "\n";
    }

    // --- cells ---
    out << "ncells " << m.faces.size() << "\n";

    for (int f = 0; f < (int)m.faces.size(); ++f) {

        int start = m.faces[f].he;
        int he = start;

        std::vector<int> verts;

        do {
            verts.push_back(m.halfEdges[he].v);
            he = m.halfEdges[he].next;

            if (he < 0 || he >= (int)m.halfEdges.size()) {
                std::cout << "Broken face loop during output\n";
                return;
            }

        } while (he != start);

        if (verts.size() < 3) continue;

        out << "c " << verts.size();
        for (int v : verts)
            out << " " << v;
        out << "\n";
    }
}


int main() {
    Model model = buildHexPatch(20, 20, 1.0);
    model.initialize();


    // Material parameters inspired by the paper's dimensionless model.
    model.Gamma = 1.;
    model.Lambda = 3;
    model.scr = 0.4;
    model.lT1 = 0.01;
    model.dt = 0.01;
    model.max_relax_iters = 10000;
    model.relax_tol = 1e-5;
    model.P0 = 3.85 * sqrt(model.A0);

    std::cout << "Initial cells: " << model.cells.size() << "\n";
    std::cout << "Initial vertices: " << model.vertices.size() << "\n";
    std::cout << "Preferred shape: " << model.P0/sqrt(model.A0) << "\n";

    const int steps = 90;
    int s = 0;
    const int outputEvery = 10; // write every N steps
    while (s <= steps) {

	const double strain = 0.01 * s;
        if (s % outputEvery == 0) {
	    writeFrame(model, "frame_" + std::to_string(s) + ".vmodel", s);

        std::cout << "step " << s
                  << " strain=" << strain
                  << " energy=" << model.energy()
                  << " T1=" << model.countT1
                  << " T4=" << model.countT4
                  << " vertices=" << model.vertices.size()
                  << " cells=" << model.cells.size()
                  << "\n";
        }

        model.relaxToEquilibrium(strain);

        // If the sample becomes too fragmented, stop.
        if (model.countT4 > 50) break;
	s++;
    }
    writeFrame(model, "frame_" + std::to_string(s) + ".vmodel", s);

    std::cout << "Done. Final T1 count: " << model.countT1 << "\n";
    std::cout << "Done. Final T4 count: " << model.countT4 << "\n";
    return 0;
}

