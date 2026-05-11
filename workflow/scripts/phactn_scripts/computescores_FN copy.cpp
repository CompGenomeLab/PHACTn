// computescores.cpp
// C++ port of computescores_raw_wtNTnorm.R
//
// Build: g++ -std=c++17 -O2 -o computescores computescores.cpp
// Run:   ./computescores <tree.nwk> <ancestral.rst> <msa.fasta> <output_name> <human_id> <parameters>
//
// <parameters> is a comma-separated list, e.g. "0,mean,CountNodes_1"
// Positions are computed for every site ("all").
//
// The program writes, for each parameter P:
//   <output_name>_wl_param_<P>.csv   (with-leaf scores)
//   <output_name>_wol_param_<P>.csv  (without-leaf scores)
//
// Columns: Pos/NT, A, T, G, C
//
// This is a faithful translation of the R script's numerical behaviour.
// Indexing is 1-based where the R code uses 1-based indexing (e.g. leaf/node
// numbering follows ape/tidytree conventions: leaves are 1..num_leaves,
// internal nodes are num_leaves+1..num_leaves+num_nodes, with the root at
// num_leaves+1).

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

// ---------------------------------------------------------------------------
// Small utilities
// ---------------------------------------------------------------------------

static std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

static std::vector<std::string> split(const std::string& s, char delim) {
    std::vector<std::string> out;
    std::string cur;
    for (char c : s) {
        if (c == delim) { out.push_back(cur); cur.clear(); }
        else cur.push_back(c);
    }
    out.push_back(cur);
    return out;
}

static std::string to_upper(std::string s) {
    for (auto& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

// A, T, G, C -> 1,2,3,4  ;  anything else -> 5
static int nt_to_num(char nt) {
    char u = static_cast<char>(std::toupper(static_cast<unsigned char>(nt)));
    switch (u) {
        case 'A': return 1;
        case 'T': return 2;
        case 'U': return 2; // treat U as T (some RNAs)
        case 'G': return 3;
        case 'C': return 4;
        default:  return 5;
    }
}

static std::vector<int> nt_to_num_vec(const std::string& seq) {
    std::vector<int> out;
    out.reserve(seq.size());
    for (char c : seq) out.push_back(nt_to_num(c));
    return out;
}

static const std::array<std::string, 4> NUCS = {"A", "T", "G", "C"};

// ---------------------------------------------------------------------------
// Tree representation (parsed from Newick)
// ---------------------------------------------------------------------------
//
// We follow ape/tidytree numbering conventions so that behaviour matches R:
//   - Leaves are numbered 1..num_leaves (1-based).
//   - Internal nodes are numbered num_leaves+1..num_leaves+num_nodes.
//   - The root is num_leaves+1.
//   - Leaves are numbered in the order they appear in the Newick traversal
//     (ape's read.tree does the same for a simple Newick string).
//   - Internal nodes are numbered in the order they are *closed* during the
//     Newick parse (again matching ape's convention).
//
// For each node (leaf or internal) we store its parent (0 if root) and
// its branch length (length of the edge leading to its parent; 0 for root).

struct Tree {
    int num_leaves = 0;
    int num_nodes = 0;                 // number of internal nodes
    std::vector<std::string> tip_label;// size num_leaves; 1-based indexing via [i-1]
    // For every node index 1..num_leaves+num_nodes:
    std::vector<int> parent;           // parent[i] = 0 if root, else parent index (1-based)
    std::vector<double> branch_length; // length of edge to parent (0 for root)
    // Children adjacency for convenience:
    std::vector<std::vector<int>> children; // children[i] = list of child node indices
    // For internal nodes, the "label" in tidytree is "NodeK" where K is the raxml/codeml id.
    // We store it per internal node index (offset by num_leaves):
    //   internal_label[k-1] is the label of internal node (num_leaves + k).
    std::vector<std::string> internal_label;

    int total() const { return num_leaves + num_nodes; }
};

// Newick parser. Handles: labels (quoted or unquoted), branch lengths,
// internal-node labels (after the closing paren), and nested comments in [].
// We number leaves in tip-encounter order and internal nodes in the order
// they close (ape convention for plain Newick).
class NewickParser {
public:
    explicit NewickParser(const std::string& s) : s_(s), pos_(0) {}

    Tree parse() {
        Tree t;
        // Pass 1: build a temporary node tree structure with children.
        NodeTmp* root = parseSubtree(t);
        // After the root subtree, we may see an internal label and/or branch length, then ';'.
        readLabelAndLength(root);
        skipWhitespace();
        if (pos_ < s_.size() && s_[pos_] == ';') ++pos_;

        // Now assign ape-like numbering:
        //   Leaves: DFS order of first encounter (i.e. left-to-right).
        //   Internal nodes: order in which they finished (post-order).
        // The parser already produced them in those orders; we just walk and number.

        // Collect leaves (preorder left-to-right) and internal nodes (postorder).
        std::vector<NodeTmp*> leaves;
        std::vector<NodeTmp*> internals;
        collect(root, leaves, internals);

        t.num_leaves = static_cast<int>(leaves.size());
        t.num_nodes = static_cast<int>(internals.size());

        // Assign ids.
        for (int i = 0; i < (int)leaves.size(); ++i) leaves[i]->id = i + 1;
        for (int k = 0; k < (int)internals.size(); ++k) internals[k]->id = t.num_leaves + k + 1;
        // Root in ape convention is num_leaves + 1. That requires the *first*
        // closed internal node to be the root. Newick parse closes the outermost
        // internal last (post-order puts root at the end). Re-map to match ape:
        // ape puts root at num_leaves+1 and then numbers internals in *preorder*
        // starting from the root. To match this exactly, recompute internal ids in
        // a preorder traversal.
        internals.clear();
        collectInternalsPreorder(root, internals);
        for (int k = 0; k < (int)internals.size(); ++k) internals[k]->id = t.num_leaves + k + 1;

        // Allocate Tree arrays (1-based)
        int N = t.num_leaves + t.num_nodes;
        t.parent.assign(N + 1, 0);
        t.branch_length.assign(N + 1, 0.0);
        t.children.assign(N + 1, {});
        t.tip_label.assign(t.num_leaves, "");
        t.internal_label.assign(t.num_nodes, "");

        // Fill in
        std::function<void(NodeTmp*)> fill = [&](NodeTmp* n) {
            if (n->parent) {
                t.parent[n->id] = n->parent->id;
                t.children[n->parent->id].push_back(n->id);
            } else {
                t.parent[n->id] = 0;
            }
            t.branch_length[n->id] = n->branch_length;
            if (n->is_leaf) {
                t.tip_label[n->id - 1] = n->label;
            } else {
                t.internal_label[n->id - t.num_leaves - 1] = n->label;
            }
            for (auto* c : n->children) fill(c);
        };
        fill(root);

        return t;
    }

private:
    struct NodeTmp {
        bool is_leaf = false;
        std::string label;
        double branch_length = 0.0;
        NodeTmp* parent = nullptr;
        std::vector<NodeTmp*> children;
        int id = 0;
        // memory held via owner_ below
    };

    const std::string& s_;
    size_t pos_;
    std::vector<std::unique_ptr<NodeTmp>> owner_;

    NodeTmp* make() {
        owner_.emplace_back(std::make_unique<NodeTmp>());
        return owner_.back().get();
    }

    void skipWhitespace() {
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if (std::isspace(static_cast<unsigned char>(c))) { ++pos_; continue; }
            if (c == '[') { // comment
                int depth = 1; ++pos_;
                while (pos_ < s_.size() && depth > 0) {
                    if (s_[pos_] == '[') ++depth;
                    else if (s_[pos_] == ']') --depth;
                    ++pos_;
                }
                continue;
            }
            break;
        }
    }

    // Parse a subtree. Returns the root of that subtree.
    NodeTmp* parseSubtree(Tree& t) {
        skipWhitespace();
        if (pos_ >= s_.size()) throw std::runtime_error("Unexpected end of Newick string");
        if (s_[pos_] == '(') {
            // Internal
            ++pos_;
            NodeTmp* n = make();
            n->is_leaf = false;
            while (true) {
                skipWhitespace();
                NodeTmp* child = parseSubtree(t);
                readLabelAndLength(child);
                child->parent = n;
                n->children.push_back(child);
                skipWhitespace();
                if (pos_ < s_.size() && s_[pos_] == ',') { ++pos_; continue; }
                if (pos_ < s_.size() && s_[pos_] == ')') { ++pos_; break; }
                throw std::runtime_error("Newick parse error: expected , or )");
            }
            return n;
        } else {
            // Leaf
            NodeTmp* n = make();
            n->is_leaf = true;
            // label will be read by caller via readLabelAndLength
            return n;
        }
    }

    // After parseSubtree returns for a node, the caller reads its label/length.
    // For a leaf this sets the label and length; for an internal node this sets
    // the optional internal label and length.
    void readLabelAndLength(NodeTmp* n) {
        skipWhitespace();
        // Read label (may be empty for internals)
        std::string label;
        if (pos_ < s_.size() && s_[pos_] == '\'') {
            // quoted label
            ++pos_;
            while (pos_ < s_.size()) {
                if (s_[pos_] == '\'') {
                    if (pos_ + 1 < s_.size() && s_[pos_ + 1] == '\'') {
                        label.push_back('\''); pos_ += 2;
                    } else { ++pos_; break; }
                } else { label.push_back(s_[pos_]); ++pos_; }
            }
        } else {
            while (pos_ < s_.size()) {
                char c = s_[pos_];
                if (c == ':' || c == ',' || c == ')' || c == '(' || c == ';' || c == '[')
                    break;
                label.push_back(c);
                ++pos_;
            }
            label = trim(label);
        }
        n->label = label;
        skipWhitespace();
        if (pos_ < s_.size() && s_[pos_] == ':') {
            ++pos_;
            skipWhitespace();
            // read a number
            size_t start = pos_;
            while (pos_ < s_.size()) {
                char c = s_[pos_];
                if ((c >= '0' && c <= '9') || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E')
                    ++pos_;
                else break;
            }
            std::string num = s_.substr(start, pos_ - start);
            if (!num.empty()) {
                try { n->branch_length = std::stod(num); }
                catch (...) { n->branch_length = 0.0; }
            }
        }
    }

    // Gather leaves in left-to-right (preorder) and internals in postorder.
    void collect(NodeTmp* n, std::vector<NodeTmp*>& leaves, std::vector<NodeTmp*>& internals) {
        if (n->is_leaf) { leaves.push_back(n); return; }
        for (auto* c : n->children) collect(c, leaves, internals);
        internals.push_back(n);
    }

    void collectInternalsPreorder(NodeTmp* n, std::vector<NodeTmp*>& internals) {
        if (n->is_leaf) return;
        internals.push_back(n);
        for (auto* c : n->children) collectInternalsPreorder(c, internals);
    }
};

static std::string read_file_to_string(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open file: " + path);
    std::stringstream ss; ss << f.rdbuf();
    return ss.str();
}

// ---------------------------------------------------------------------------
// FASTA reader
// ---------------------------------------------------------------------------

static std::unordered_map<std::string, std::string> read_fasta(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open FASTA: " + path);
    std::unordered_map<std::string, std::string> out;
    std::string line, name;
    std::string seq;
    auto flush = [&]() {
        if (!name.empty()) out.emplace(name, seq);
        name.clear(); seq.clear();
    };
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            flush();
            // Take the first token after '>' as the name (matches bio3d behaviour
            // for typical FASTA headers).
            std::string hdr = line.substr(1);
            size_t sp = hdr.find_first_of(" \t");
            name = (sp == std::string::npos) ? hdr : hdr.substr(0, sp);
        } else {
            seq += line;
        }
    }
    flush();
    return out;
}

// ---------------------------------------------------------------------------
// RST (ancestral probabilities) reader
// ---------------------------------------------------------------------------
//
// Expected format (tab-separated, header present):
//   Node<TAB>Site<TAB>...<TAB>p_A<TAB>p_T<TAB>p_G<TAB>p_C  (or some ordering)
// The first column's values look like "NodeN" or may already be integers; we
// strip the "Node" prefix if present. Columns 4..N are per-nucleotide probs;
// their header names (after stripping the leading "p_") give the nucleotide
// identity. This mirrors the R code at lines 42-45.

struct RstTable {
    std::vector<std::string> colnames;                // full column names (after p_ strip on 4..N)
    std::vector<int> node;                            // length = nrows
    std::vector<int> site;                            // length = nrows
    // probs[row][k] = probability of nucleotide nt_cols[k]
    std::vector<std::vector<double>> probs;
    std::vector<int> nt_cols;                         // 1-based A/T/G/C ids for the prob columns
};

static RstTable read_rst(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open RST: " + path);
    std::string line;
    // Header
    if (!std::getline(f, line)) throw std::runtime_error("Empty RST file");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    auto cols = split(line, '\t');
    if (cols.size() < 4) {
        // Fallback: try whitespace split
        std::istringstream iss(line);
        cols.clear();
        std::string tok;
        while (iss >> tok) cols.push_back(tok);
    }
    RstTable t;
    t.colnames = cols;
    // Strip leading "p_" from columns 4..end (index 3..end)
    for (size_t i = 3; i < t.colnames.size(); ++i) {
        const std::string prefix = "p_";
        if (t.colnames[i].rfind(prefix, 0) == 0)
            t.colnames[i] = t.colnames[i].substr(prefix.size());
    }
    // nt ids
    for (size_t i = 3; i < t.colnames.size(); ++i) {
        int v = nt_to_num(t.colnames[i].empty() ? ' ' : t.colnames[i][0]);
        t.nt_cols.push_back(v);
    }
    // Rows
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        auto fields = split(line, '\t');
        if (fields.size() < cols.size()) {
            // try whitespace
            std::istringstream iss(line);
            fields.clear();
            std::string tok;
            while (iss >> tok) fields.push_back(tok);
        }
        if (fields.size() < cols.size()) {
            // tolerate short rows by padding with empty
            fields.resize(cols.size(), "");
        }
        // Node field: strip "Node" if present
        std::string nd = fields[0];
        if (nd.rfind("Node", 0) == 0) nd = nd.substr(4);
        int node = 0;
        try { node = std::stoi(nd); } catch (...) { node = 0; }
        int site = 0;
        try { site = std::stoi(fields[1]); } catch (...) { site = 0; }
        std::vector<double> p(t.nt_cols.size(), 0.0);
        for (size_t i = 3; i < cols.size(); ++i) {
            try { p[i - 3] = std::stod(fields[i]); } catch (...) { p[i - 3] = 0.0; }
        }
        t.node.push_back(node);
        t.site.push_back(site);
        t.probs.push_back(std::move(p));
    }
    return t;
}

// ---------------------------------------------------------------------------
// Tree distances
// ---------------------------------------------------------------------------

// Returns a full (N+1) x (N+1) distance matrix, 1-based indexing.
// N = num_leaves + num_nodes. dd[0][*] and dd[*][0] are unused.
static std::vector<std::vector<double>> dist_nodes_all(const Tree& tr) {
    int N = tr.total();
    std::vector<std::vector<double>> D(N + 1, std::vector<double>(N + 1, 0.0));
    // BFS from each node along the undirected edge set (each non-root node
    // has an edge to its parent with weight = branch_length).
    // Build adjacency with weights.
    std::vector<std::vector<std::pair<int, double>>> adj(N + 1);
    for (int i = 1; i <= N; ++i) {
        int p = tr.parent[i];
        if (p != 0) {
            double w = tr.branch_length[i];
            adj[i].emplace_back(p, w);
            adj[p].emplace_back(i, w);
        }
    }
    // For a tree, BFS gives shortest paths correctly because there's a unique path.
    for (int src = 1; src <= N; ++src) {
        std::vector<char> seen(N + 1, 0);
        std::queue<int> q;
        q.push(src); seen[src] = 1; D[src][src] = 0.0;
        while (!q.empty()) {
            int u = q.front(); q.pop();
            for (auto [v, w] : adj[u]) {
                if (!seen[v]) {
                    seen[v] = 1;
                    D[src][v] = D[src][u] + w;
                    q.push(v);
                }
            }
        }
    }
    return D;
}

// ---------------------------------------------------------------------------
// Weight functions (mirror weight_fnc in R)
// ---------------------------------------------------------------------------
//
// Inputs:
//   d_n : length num_nodes (1-based indexed by internal node order: k=1..num_nodes
//         corresponds to tree node id (num_leaves + k)).  We pass it as a vector
//         of length num_nodes (0-indexed here), representing the distance from
//         the node_human-rooted distance set (already offset by human_leaf_len
//         in the R code).
//   d_l : length num_leaves; d_l[i-1] = distance from leaf i to human leaf.
//   human_plc : 1-based leaf index of the human.
//   leaves_conn : length num_leaves. Each entry = "number of nodes between this
//                 leaf and the human leaf" (as computed by the R BFS).
//   nodes_conn  : length num_nodes.
//
// Returns (weight_leaf, weight_node) concatenated.

struct Weights {
    std::vector<double> leaf; // size num_leaves
    std::vector<double> node; // size num_nodes
};

static double vec_min(const std::vector<double>& v) {
    return *std::min_element(v.begin(), v.end());
}
static double vec_max(const std::vector<double>& v) {
    return *std::max_element(v.begin(), v.end());
}
static double vec_mean(const std::vector<double>& v) {
    if (v.empty()) return 0.0;
    double s = 0; for (double x : v) s += x; return s / v.size();
}
static double vec_median(std::vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    if (n % 2 == 1) return v[n / 2];
    return 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static Weights weight_fnc(const std::vector<double>& d_n,
                          const std::vector<double>& d_l,
                          int human_plc, // 1-based
                          const std::string& parameter,
                          const std::vector<double>& leaves_conn,
                          const std::vector<double>& nodes_conn,
                          double param_min_global /* for MinThreshold* */) {
    Weights W;
    int num_leaves = (int)d_l.size();
    int num_nodes  = (int)d_n.size();
    W.leaf.assign(num_leaves, 0.0);
    W.node.assign(num_nodes, 0.0);

    auto d_l_without_human = [&]() {
        std::vector<double> v; v.reserve(num_leaves - 1);
        for (int i = 0; i < num_leaves; ++i)
            if (i + 1 != human_plc) v.push_back(d_l[i]);
        return v;
    };

    if (parameter == "0") {
        auto dln = d_l_without_human();
        double min_l = vec_min(dln);
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = 1.0 / (d_l[i] / min_l + 1.0);
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = 1.0 / (d_n[k] / min_l + 1.0);
    } else if (parameter == "0_MinNode") {
        double min_l = vec_min(d_n);
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = 1.0 / (d_l[i] / min_l + 1.0);
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = 1.0 / (d_n[k] / min_l + 1.0);
    } else if (parameter == "0_MinNode_Mix") {
        double min_l = vec_min(d_n);
        std::vector<double> wn1(num_nodes), wl1(num_leaves);
        for (int i = 0; i < num_leaves; ++i) wl1[i] = 1.0 / (d_l[i] / min_l + 1.0);
        for (int k = 0; k < num_nodes; ++k)  wn1[k] = 1.0 / (d_n[k] / min_l + 1.0);
        std::vector<double> combined; combined.reserve(num_nodes + num_leaves);
        combined.insert(combined.end(), d_n.begin(), d_n.end());
        combined.insert(combined.end(), d_l.begin(), d_l.end());
        double param = vec_mean(combined);
        for (int i = 0; i < num_leaves; ++i) {
            double wl2 = std::exp(-d_l[i] * d_l[i] / (param * param));
            W.leaf[i] = std::sqrt(wl1[i] * wl2);
        }
        for (int k = 0; k < num_nodes; ++k) {
            double wn2 = std::exp(-d_n[k] * d_n[k] / (param * param));
            W.node[k] = std::sqrt(wn1[k] * wn2);
        }
    } else if (parameter == "0_MinNode_Mix2") {
        double min_l = vec_min(d_n);
        std::vector<double> wn1(num_nodes), wl1(num_leaves);
        for (int i = 0; i < num_leaves; ++i) wl1[i] = 1.0 / (d_l[i] / min_l + 1.0);
        for (int k = 0; k < num_nodes; ++k)  wn1[k] = 1.0 / (d_n[k] / min_l + 1.0);
        std::vector<double> combined; combined.reserve(num_nodes + num_leaves);
        combined.insert(combined.end(), d_n.begin(), d_n.end());
        combined.insert(combined.end(), d_l.begin(), d_l.end());
        double param = vec_mean(combined);
        for (int i = 0; i < num_leaves; ++i) {
            double wl2 = std::exp(-d_l[i] * d_l[i] / (param * param)) / 2.0;
            W.leaf[i] = std::sqrt(wl1[i] * wl2);
        }
        for (int k = 0; k < num_nodes; ++k) {
            double wn2 = std::exp(-d_n[k] * d_n[k] / (param * param)) / 2.0;
            W.node[k] = std::sqrt(wn1[k] * wn2);
        }
    } else if (parameter == "mean") {
        std::vector<double> combined; combined.reserve(num_nodes + num_leaves);
        combined.insert(combined.end(), d_n.begin(), d_n.end());
        combined.insert(combined.end(), d_l.begin(), d_l.end());
        double param = vec_mean(combined);
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = std::exp(-d_l[i] * d_l[i] / (param * param));
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = std::exp(-d_n[k] * d_n[k] / (param * param));
    } else if (parameter == "median") {
        std::vector<double> combined; combined.reserve(num_nodes + num_leaves);
        combined.insert(combined.end(), d_n.begin(), d_n.end());
        combined.insert(combined.end(), d_l.begin(), d_l.end());
        double param = vec_median(combined);
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = std::exp(-d_l[i] * d_l[i] / (param * param));
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = std::exp(-d_n[k] * d_n[k] / (param * param));
    } else if (parameter == "X") {
        // Follows R: weight is exp(-d^2)/2, with human_plc leaf forced to 1.
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = std::exp(-d_l[i] * d_l[i]) / 2.0;
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = std::exp(-d_n[k] * d_n[k]) / 2.0;
        if (human_plc >= 1 && human_plc <= num_leaves) W.leaf[human_plc - 1] = 1.0;
    } else if (parameter == "CountNodes_1") {
        for (int i = 0; i < num_leaves; ++i)
            W.leaf[i] = 0.5 * (std::exp(-d_l[i] * d_l[i]) + 1.0 / leaves_conn[i]);
        for (int k = 0; k < num_nodes; ++k)
            W.node[k] = 0.5 * (std::exp(-d_n[k] * d_n[k]) + 1.0 / nodes_conn[k]);
    } else if (parameter == "CountNodes_2") {
        for (int i = 0; i < num_leaves; ++i)
            W.leaf[i] = 0.5 * (std::exp(-d_l[i] * d_l[i]) + std::exp(-leaves_conn[i] * leaves_conn[i]));
        for (int k = 0; k < num_nodes; ++k)
            W.node[k] = 0.5 * (std::exp(-d_n[k] * d_n[k]) + std::exp(-nodes_conn[k] * nodes_conn[k]));
    } else if (parameter == "CountNodes_3") {
        for (int i = 0; i < num_leaves; ++i)
            W.leaf[i] = std::sqrt(std::exp(-d_l[i] * d_l[i]) * (1.0 / leaves_conn[i]));
        for (int k = 0; k < num_nodes; ++k)
            W.node[k] = std::sqrt(std::exp(-d_n[k] * d_n[k]) * (1.0 / nodes_conn[k]));
    } else if (parameter == "CountNodes_4") {
        for (int i = 0; i < num_leaves; ++i)
            W.leaf[i] = std::exp(-d_l[i] * leaves_conn[i]); // (sqrt(x))^2 == x
        for (int k = 0; k < num_nodes; ++k)
            W.node[k] = std::exp(-d_n[k] * nodes_conn[k]);
    } else if (parameter == "Equal") {
        std::fill(W.leaf.begin(), W.leaf.end(), 1.0);
        std::fill(W.node.begin(), W.node.end(), 1.0);
    } else if (parameter == "MinThreshold") {
        std::vector<double> combined; combined.reserve(num_nodes + num_leaves);
        combined.insert(combined.end(), d_n.begin(), d_n.end());
        combined.insert(combined.end(), d_l.begin(), d_l.end());
        double max_dis = vec_max(combined);
        double pmin = param_min_global;
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = (-1.0 + pmin) / max_dis * d_l[i] + 1.0;
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = (-1.0 + pmin) / max_dis * d_n[k] + 1.0;
    } else if (parameter == "MinThreshold_Gauss") {
        std::vector<double> combined; combined.reserve(num_nodes + num_leaves);
        combined.insert(combined.end(), d_n.begin(), d_n.end());
        combined.insert(combined.end(), d_l.begin(), d_l.end());
        double max_dis = vec_max(combined);
        double pmin = param_min_global;
        double param = std::sqrt(-max_dis * max_dis / std::log(pmin));
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = std::exp(-d_l[i] * d_l[i] / (param * param));
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = std::exp(-d_n[k] * d_n[k] / (param * param));
    } else {
        // numeric parameter
        double param = 0.0;
        try { param = std::stod(parameter); }
        catch (...) { throw std::runtime_error("Unknown parameter: " + parameter); }
        for (int i = 0; i < num_leaves; ++i) W.leaf[i] = std::exp(-d_l[i] * d_l[i] / (param * param));
        for (int k = 0; k < num_nodes; ++k)  W.node[k] = std::exp(-d_n[k] * d_n[k] / (param * param));
    }
    return W;
}

// ---------------------------------------------------------------------------
// Main scoring
// ---------------------------------------------------------------------------

struct PositionScore {
    std::array<double, 4> with_leaf{};
    std::array<double, 4> without_leaf{};
};

// For a single position (1-based), compute the 4-vector scores.
static PositionScore position_score(int position,
                                    const RstTable& rst,
                                    const std::vector<std::string>& msa_seqs, // indexed 0..num_leaves-1 in tip order
                                    int num_nodes, int num_leaves, int total_pos,
                                    int human_plc, int node_human,
                                    const std::vector<int>& nodes_raxml, // 1-based: nodes_raxml[k-1] = raxml id for internal k
                                    double /*human_leaf_len*/,
                                    const std::vector<std::vector<double>>& /*dist_node*/,
                                    const std::vector<std::vector<double>>& /*dist_leaf*/,
                                    const std::string& parameter,
                                    const std::vector<double>& leaves_conn,
                                    const std::vector<double>& nodes_conn,
                                    const std::vector<std::pair<int,int>>& chosen_leaves, // (parent, node) for leaves 1..num_leaves
                                    const std::vector<std::pair<int,int>>& chosen_nodes2, // ordered (far_from_human, close_to_human) pairs, size num_nodes-1
                                    const std::vector<double>& d_n, // length num_nodes
                                    const std::vector<double>& d_l, // length num_leaves
                                    double param_min_global) {
    // Build index from (site, raxml_node) -> row in rst.
    // R does: b1 = position + total_pos*(0:(num_nodes-1)); TT = x[b1,]
    // This assumes rows are grouped by site in blocks of num_nodes; we re-sort
    // by node_info anyway, so we just collect rows with site == position and
    // order them by node_info ascending. This matches R's behaviour exactly
    // without depending on file row ordering.

    // Build matrix_prob[internal_k-1][nt-1] where internal_k runs over internal
    // node ordering as sorted by codeml/raxml node id ascending, then remapped
    // via nodes_raxml.
    //
    // Step A: collect site==position rows, remember their raxml id and probs.
    struct Row { int raxml_id; std::vector<double> p; }; // p indexed by rst.nt_cols ordering
    std::vector<Row> rows;
    rows.reserve(num_nodes);
    for (size_t r = 0; r < rst.site.size(); ++r) {
        if (rst.site[r] == position) {
            rows.push_back({rst.node[r], rst.probs[r]});
        }
    }
    // Sort by raxml_id ascending (R: sort(node_info, decreasing=FALSE))
    std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b){ return a.raxml_id < b.raxml_id; });

    // Build a map from raxml_id -> (A,T,G,C) prob vector
    std::unordered_map<int, std::array<double,4>> probs_by_raxml;
    for (const auto& row : rows) {
        std::array<double, 4> v{0,0,0,0};
        for (size_t c = 0; c < rst.nt_cols.size(); ++c) {
            int nt = rst.nt_cols[c]; // 1..5
            if (nt >= 1 && nt <= 4) v[nt - 1] = row.p[c];
        }
        probs_by_raxml[row.raxml_id] = v;
    }

    // matrix_prob indexed 1..num_nodes corresponding to internal node k
    // (tree id num_leaves + k). We look up via nodes_raxml[k-1].
    std::vector<std::array<double,4>> matrix_prob(num_nodes, {0,0,0,0});
    for (int k = 1; k <= num_nodes; ++k) {
        int raxml_id = nodes_raxml[k - 1];
        auto it = probs_by_raxml.find(raxml_id);
        if (it != probs_by_raxml.end()) matrix_prob[k - 1] = it->second;
        // else: leave zeros (R behaviour: rows missing from RST -> 0)
    }

    // ---- Leaves ----
    const std::string& positions_in_leaves = [&]() -> const std::string& {
        // msa_seqs[i] is the aligned sequence for leaf (i+1).
        return msa_seqs[0]; // placeholder, actual access below
    }();
    (void)positions_in_leaves;

    std::vector<int> position_num(num_leaves, 5);
    for (int i = 0; i < num_leaves; ++i) {
        const std::string& seq = msa_seqs[i];
        if (position >= 1 && position <= (int)seq.size())
            position_num[i] = nt_to_num(seq[position - 1]);
        else
            position_num[i] = 5;
    }

    // prob_leaves[i][nt-1] = 1 if leaf i has that nt, else 0 (gaps/N -> all zeros)
    std::vector<std::array<double,4>> prob_leaves(num_leaves, {0,0,0,0});
    std::vector<int> gaps;
    for (int i = 0; i < num_leaves; ++i) {
        int n = position_num[i];
        if (n >= 1 && n <= 4) prob_leaves[i][n - 1] = 1.0;
        else gaps.push_back(i + 1); // 1-based
    }

    // diff_leaves[i] = prob_leaves[i] - matrix_prob[parent_internal_idx]
    // parent_internal_idx: chosen_leaves[i].parent - num_leaves  (1-based internal k)
    std::vector<std::array<double,4>> diff_leaves(num_leaves, {0,0,0,0});
    std::vector<std::array<double,4>> diff_nodes;
    std::array<double,4> vect_human{0,0,0,0};

    if (num_nodes == 1) {
        // Every leaf's parent is the sole internal node (k=1).
        for (int i = 0; i < num_leaves; ++i)
            for (int c = 0; c < 4; ++c)
                diff_leaves[i][c] = prob_leaves[i][c] - matrix_prob[0][c];
        diff_nodes.assign(1, {0,0,0,0});
        vect_human = matrix_prob[0];
    } else {
        for (int i = 0; i < num_leaves; ++i) {
            int parent = chosen_leaves[i].first; // tree id
            int k = parent - num_leaves;         // 1-based internal index
            for (int c = 0; c < 4; ++c)
                diff_leaves[i][c] = prob_leaves[i][c] - matrix_prob[k - 1][c];
        }
        diff_nodes.assign(num_nodes - 1, {0,0,0,0});
        for (int r = 0; r < num_nodes - 1; ++r) {
            int a_id = chosen_nodes2[r].first  - num_leaves;
            int b_id = chosen_nodes2[r].second - num_leaves;
            for (int c = 0; c < 4; ++c)
                diff_nodes[r][c] = matrix_prob[a_id - 1][c] - matrix_prob[b_id - 1][c];
        }
        vect_human = matrix_prob[node_human - num_leaves - 1];
    }
    // Flip the human leaf's row sign (R: diff_leaves[human_plc,] <- -diff_leaves[human_plc,])
    for (int c = 0; c < 4; ++c) diff_leaves[human_plc - 1][c] = -diff_leaves[human_plc - 1][c];

    // ---- Weights ----
    Weights W = weight_fnc(d_n, d_l, human_plc, parameter, leaves_conn, nodes_conn, param_min_global);

    // ---- Score aggregation ----
    std::array<double,4> score{0,0,0,0};

    if (num_nodes != 1) {
        for (int c = 0; c < 4; ++c) {
            double s = 0.0;
            for (int r = 0; r < num_nodes - 1; ++r) {
                double dif = diff_nodes[r][c];
                if (dif < 0.0) dif = 0.0;
                int sel_node = chosen_nodes2[r].first - num_leaves; // 1-based
                s += W.node[sel_node - 1] * dif;
            }
            score[c] += s;
        }
    }

    // NOVEL 29.03: zero-out human's observed nt in vect_human, then add weighted
    int nt_f = position_num[human_plc - 1]; // 1..4 or 5
    if (nt_f != 5) vect_human[nt_f - 1] = 0.0;

    std::array<double,4> score_without_leaf = score;
    int k_human = node_human - num_leaves; // 1-based internal index for human's parent
    for (int c = 0; c < 4; ++c) {
        score_without_leaf[c] += W.node[k_human - 1] * vect_human[c];
        score[c]              += W.node[k_human - 1] * vect_human[c];
    }

    // Leaves contribution
    for (int c = 0; c < 4; ++c) {
        double s = 0.0;
        for (int i = 0; i < num_leaves; ++i) {
            if (i + 1 == human_plc) continue;
            double dif = diff_leaves[i][c];
            // gaps -> 0
            // position_num[i] == 5 (gap) was already set so diff could be nonzero
            // (prob_leaves is all zeros for gaps, but matrix_prob may not be), so
            // we must explicitly zero these out to match the R code.
            if (position_num[i] == 5) dif = 0.0;
            if (dif < 0.0) dif = 0.0;
            s += W.leaf[i] * dif;
        }
        score[c] += s;
    }

    // Human leaf contribution (R: add weight_leaf[human_plc]*1 to score[nt_f] and score_without_leaf[nt_f])
    if (nt_f != 5) {
        score[nt_f - 1]              += W.leaf[human_plc - 1] * 1.0;
        score_without_leaf[nt_f - 1] += W.leaf[human_plc - 1] * 1.0;
    }

    // Normalise by human_nt_count = count of leaves with same nt as human (gaps
    // not counted since 5 != any of 1..4, matches R's sum(position_num == nt_f))
    int human_nt_count = 0;
    for (int i = 0; i < num_leaves; ++i)
        if (position_num[i] == nt_f) ++human_nt_count;
    if (human_nt_count == 0) human_nt_count = 1; // avoid div-by-zero; happens only if nt_f == 5 and no gaps
                                                 // match R: R would give Inf/NaN; we return raw score.

    PositionScore out;
    for (int c = 0; c < 4; ++c) {
        out.with_leaf[c]    = score[c]              / human_nt_count;
        out.without_leaf[c] = score_without_leaf[c] / human_nt_count;
    }
    return out;
}

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

static void write_csv(const std::string& path,
                      const std::vector<int>& positions,
                      const std::vector<PositionScore>& rows,
                      bool with_leaf) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("Cannot write: " + path);
    f << "Pos/NT,A,T,G,C\n";
    f.setf(std::ios::scientific);
    f.precision(15);
    for (size_t i = 0; i < positions.size(); ++i) {
        f << positions[i];
        const auto& s = with_leaf ? rows[i].with_leaf : rows[i].without_leaf;
        for (int c = 0; c < 4; ++c) f << "," << s[c];
        f << "\n";
    }
}

int main(int argc, char** argv) {
    if (argc < 7) {
        std::cerr << "Usage: " << argv[0]
                  << " <tree.nwk> <ancestral.rst> <msa.fasta> <output_name> <human_id> <parameters>\n";
        return 2;
    }
    std::string file_nwk    = argv[1];
    std::string file_rst    = argv[2];
    std::string file_fasta  = argv[3];
    std::string output_name = argv[4];
    std::string human_id    = argv[5];
    std::string params_str  = argv[6];

    // Parse inputs
    std::string nwk_text = read_file_to_string(file_nwk);
    NewickParser np(nwk_text);
    Tree tr = np.parse();

    RstTable rst = read_rst(file_rst);

    auto fasta_map = read_fasta(file_fasta);

    int num_leaves = tr.num_leaves;
    int num_nodes  = tr.num_nodes;

    // Reorder MSA by tip_label (R: msa <- msa[names_all, ])
    std::vector<std::string> msa_seqs(num_leaves);
    for (int i = 0; i < num_leaves; ++i) {
        auto it = fasta_map.find(tr.tip_label[i]);
        if (it == fasta_map.end())
            throw std::runtime_error("Tip label not found in FASTA: " + tr.tip_label[i]);
        msa_seqs[i] = it->second;
    }

    // total_pos
    int total_pos = 0;
    for (int s : rst.site) if (s > total_pos) total_pos = s;
    // If rst is empty use the MSA length:
    if (total_pos == 0 && !msa_seqs.empty()) total_pos = (int)msa_seqs[0].size();

    // Human placement
    int human_plc = 0; // 1-based leaf index
    std::string human_codeml;
    for (int i = 0; i < num_leaves; ++i) {
        if (tr.tip_label[i].find(human_id) != std::string::npos) {
            human_codeml = tr.tip_label[i];
            human_plc = i + 1;
            break;
        }
    }
    if (human_plc == 0)
        throw std::runtime_error("Human id not found in tree tip labels: " + human_id);
    int node_human = tr.parent[human_plc]; // tree id of parent of human leaf
    double human_leaf_len = tr.branch_length[human_plc];

    // nodes_raxml: for internal k=1..num_nodes, the raxml/codeml id parsed from its label.
    std::vector<int> nodes_raxml(num_nodes, 0);
    for (int k = 1; k <= num_nodes; ++k) {
        const std::string& lab = tr.internal_label[k - 1];
        std::string s = lab;
        // strip leading "Node" or "Branch" if present, else try to parse any integer.
        auto strip_prefix = [&](const std::string& pfx) {
            if (s.rfind(pfx, 0) == 0) s = s.substr(pfx.size());
        };
        strip_prefix("Node");
        strip_prefix("Branch");
        // Trim non-digit leading characters (e.g. if label is like "Node123_something")
        int val = 0;
        try {
            size_t idx = 0;
            // Find first digit
            while (idx < s.size() && !std::isdigit((unsigned char)s[idx])) ++idx;
            if (idx < s.size()) val = std::stoi(s.substr(idx));
        } catch (...) { val = 0; }
        nodes_raxml[k - 1] = val;
    }

    // Distances
    auto dd_all = dist_nodes_all(tr);
    // dist_leaf: num_leaves x num_leaves (1-based slice)
    // dist_node: num_nodes  x num_nodes
    // We'll use raw dd_all and index accordingly.

    // d_n: distance from node_human's position to every internal node, + human_leaf_len
    std::vector<double> d_n(num_nodes, 0.0);
    if (num_nodes == 1) {
        d_n[0] = 0.0 + human_leaf_len;
    } else {
        for (int k = 1; k <= num_nodes; ++k) {
            int tree_id = num_leaves + k;
            d_n[k - 1] = dd_all[node_human][tree_id] + human_leaf_len;
        }
    }
    // d_l: distance from human leaf to every other leaf
    std::vector<double> d_l(num_leaves, 0.0);
    for (int i = 1; i <= num_leaves; ++i) d_l[i - 1] = dd_all[human_plc][i];

    // chosen_leaves: (parent, node) for leaves 1..num_leaves
    std::vector<std::pair<int,int>> chosen_leaves(num_leaves);
    for (int i = 1; i <= num_leaves; ++i) chosen_leaves[i - 1] = {tr.parent[i], i};

    // chosen_nodes: (parent, node) for internals, skipping the root.
    // In R: chosen_nodes <- tree_info[(num_leaves+2):(num_leaves +num_nodes),c("parent", "node")]
    // i.e. skip the first internal (which is the root, num_leaves+1). That gives num_nodes-1 rows.
    std::vector<std::pair<int,int>> chosen_nodes_edges; // size num_nodes - 1
    for (int k = 2; k <= num_nodes; ++k) {
        int tree_id = num_leaves + k;
        int parent = tr.parent[tree_id];
        chosen_nodes_edges.emplace_back(parent, tree_id);
    }

    // chosen_nodes2: ordered so that [,1] is farther-from-human and [,2] is closer
    std::vector<std::pair<int,int>> chosen_nodes2;
    chosen_nodes2.reserve(chosen_nodes_edges.size());
    // For each edge (n1, n2), compare d_n at n1 vs n2 using d_n indexed by internal k = id - num_leaves
    auto dn_of = [&](int tree_id) -> double {
        int k = tree_id - num_leaves;
        if (k < 1 || k > num_nodes) return std::numeric_limits<double>::infinity();
        return d_n[k - 1];
    };
    for (auto [n1, n2] : chosen_nodes_edges) {
        double df = dn_of(n1), ds = dn_of(n2);
        if (df < ds) chosen_nodes2.emplace_back(n2, n1);
        else         chosen_nodes2.emplace_back(n1, n2);
    }

    // ---- Node-count hops from every internal node to node_human ----
    // Mirrors the R BFS that assigns nodes_conn[node_human] = 1,
    // nodes_conn[its neighbours via chosen_nodes2] = 2, etc.
    std::vector<double> nodes_conn(num_nodes, 0.0);
    nodes_conn[node_human - num_leaves - 1] = 1.0;
    // Build adjacency from chosen_nodes2: edge [far][1] (col 1 in R, index 0 here)
    // -> [close][2] (index 1 here). For the BFS we start from node_human, and
    // at each step take all entries whose 'close' side matches a frontier node.
    std::vector<int> frontier = { node_human };
    int depth = 2;
    while (!frontier.empty() && depth <= num_leaves) {
        std::vector<int> next;
        for (int f : frontier) {
            for (const auto& e : chosen_nodes2) {
                if (e.second == f) {
                    int k = e.first - num_leaves;
                    if (k >= 1 && k <= num_nodes && nodes_conn[k - 1] == 0.0) {
                        nodes_conn[k - 1] = (double)depth;
                        next.push_back(e.first);
                    }
                }
            }
        }
        frontier = std::move(next);
        ++depth;
    }

    // leaves_conn: for each leaf, the nodes_conn value at its parent.
    std::vector<double> leaves_conn(num_leaves, 0.0);
    if (num_nodes == 1) {
        for (int i = 0; i < num_leaves; ++i) leaves_conn[i] = nodes_conn[0];
    } else {
        for (int i = 0; i < num_leaves; ++i) {
            int parent = chosen_leaves[i].first;
            int k = parent - num_leaves;
            leaves_conn[i] = nodes_conn[k - 1];
        }
    }

    // Parameters list
    auto parameters = split(params_str, ',');
    for (auto& p : parameters) p = trim(p);

    // Positions: "all"
    std::vector<int> positions; positions.reserve(total_pos);
    for (int p = 1; p <= total_pos; ++p) positions.push_back(p);

    // param_min_global: R reads it from a free variable `param_min` which is never
    // bound in this script. We expose it via environment variable PARAM_MIN for
    // reproducibility if MinThreshold* parameters are used; otherwise default to 0.1.
    double param_min_global = 0.1;
    if (const char* e = std::getenv("PARAM_MIN")) {
        try { param_min_global = std::stod(e); } catch (...) {}
    }

    // Compute for each parameter
    for (const std::string& param : parameters) {
        std::vector<PositionScore> results(positions.size());
        for (size_t i = 0; i < positions.size(); ++i) {
            results[i] = position_score(
                positions[i], rst, msa_seqs,
                num_nodes, num_leaves, total_pos,
                human_plc, node_human, nodes_raxml, human_leaf_len,
                /*dist_node*/ dd_all, /*dist_leaf*/ dd_all,
                param, leaves_conn, nodes_conn,
                chosen_leaves, chosen_nodes2,
                d_n, d_l, param_min_global);
        }

        // Build filename (matches R's ifelse logic: "0" -> "max05", "X" -> "max05_Gauss",
        // else the parameter string unchanged).
        std::string filename = param;
        if (param == "0") filename = "max05";
        else if (param == "X") filename = "max05_Gauss";

        std::string path_wl  = output_name + "_wl_param_"  + filename + ".csv";
        std::string path_wol = output_name + "_wol_param_" + filename + ".csv";
        write_csv(path_wl,  positions, results, true);
        write_csv(path_wol, positions, results, false);
        std::cerr << "Wrote " << path_wl  << "\n";
        std::cerr << "Wrote " << path_wol << "\n";
    }

    return 0;
}
