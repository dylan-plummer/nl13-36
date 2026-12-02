// Count four-cliques through each edge incident to mark zero above every base point.
// The caller checks that simultaneous translations of the nine marks preserve the graph.
#include <cstdint>
#include <vector>
extern "C" int edge_counts(const uint8_t* graph, int n, int* result) {
    const int words=(n+63)/64;
    std::vector<uint64_t> rows(n*words), common(words);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j)
        if (graph[i*n+j]) rows[i*words+j/64] |= uint64_t(1)<<(j%64);
    for (int u=0;u<n;u+=9) for (int v=0;v<n;++v) {
        if (!graph[u*n+v]) continue;
        for (int h=0;h<words;++h) common[h]=rows[u*words+h]&rows[v*words+h];
        int count=0;
        for (int h=0;h<words;++h) {
            uint64_t w=common[h];
            while (w) {
                const int z=h*64+__builtin_ctzll(w);
                for (int j=0;j<words;++j) count+=__builtin_popcountll(common[j]&rows[z*words+j]);
                w&=w-1;
            }
        }
        if (count%2) return 1;
        result[(u/9)*n+v]=count/2;
    }
    return 0;
}
