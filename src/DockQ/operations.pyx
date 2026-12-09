#cython: language_level=3
import numpy as np
cimport numpy as np
import cython
from libc.stdlib cimport malloc, free

@cython.boundscheck(False)
@cython.wraparound(False)
def residue_distances(float [:,:] atom_coordinates1, float [:,:] atom_coordinates2, long [:] atoms_per_res1, long [:] atoms_per_res2):
    cdef:
        int i, j, x, y, i_atoms, j_atoms, cum_i_atoms, cum_j_atoms, cum_i_atoms_end, cum_j_atoms_end
        int n_res_i = atoms_per_res1.shape[0]
        int n_res_j = atoms_per_res2.shape[0]
        float this_d, min_d, dx, dy, dz
        float [:,:] res_distances = np.zeros((n_res_i, n_res_j), dtype=np.float32)

    with nogil:
        cum_i_atoms = 0
        for i in range(n_res_i):
            i_atoms = atoms_per_res1[i]
            cum_i_atoms_end = cum_i_atoms + i_atoms
            cum_j_atoms = 0
            for j in range(n_res_j):
                j_atoms = atoms_per_res2[j]
                min_d = 100000.0
                cum_j_atoms_end = cum_j_atoms + j_atoms
                for x in range(cum_i_atoms, cum_i_atoms_end):
                    for y in range(cum_j_atoms, cum_j_atoms_end):
                        dx = atom_coordinates1[x, 0] - atom_coordinates2[y, 0]
                        dy = atom_coordinates1[x, 1] - atom_coordinates2[y, 1]
                        dz = atom_coordinates1[x, 2] - atom_coordinates2[y, 2]
                        this_d = dx * dx + dy * dy + dz * dz
                        if this_d < min_d:
                            min_d = this_d
                            if min_d > 1000.0:
                                break
                    if min_d > 1000.0:
                        break
                res_distances[i, j] = min_d
                cum_j_atoms = cum_j_atoms + j_atoms
            cum_i_atoms = cum_i_atoms + i_atoms

    return res_distances

@cython.boundscheck(False)
@cython.wraparound(False)
def get_fnat_stats(float [:,:] model_res_distances, float [:,:] native_res_distances, float threshold=5.0):
    cdef:
        int native_shape_0 = native_res_distances.shape[0]
        int native_shape_1 = native_res_distances.shape[1]
        int i, j
        int n_native_contacts = 0
        int n_model_contacts = 0
        int n_shared_contacts = 0
        int n_non_native_contacts = 0
        float threshold_squared

    threshold_squared = threshold * threshold
    with nogil:
        for i in range(native_shape_0):
            for j in range(native_shape_1):
                if native_res_distances[i, j] < threshold_squared:
                    n_native_contacts += 1
                    if model_res_distances[i, j] < threshold_squared:
                        n_shared_contacts += 1
                if model_res_distances[i, j] < threshold_squared:
                    n_model_contacts += 1
                    if native_res_distances[i, j] >= threshold_squared:
                        n_non_native_contacts += 1

    return (
        n_shared_contacts,
        n_non_native_contacts,
        n_native_contacts,
        n_model_contacts,
    )


@cython.boundscheck(False)
@cython.wraparound(False)
cdef void _dfs_exhaustive(
    int depth,
    int n_free,
    int n_fixed,
    int m_len,
    const int* pool_off,
    const int* pool_data,
    const int* edge_off,
    const int* edge_other,
    const int* edge_base,
    const double* scores,
    int* assign,
    unsigned char* used,
    double running,
    double* best_total_ptr,
    int* best_free_out,
    long long* visited_ptr,
) noexcept nogil:
    cdef:
        int i, m, u, p, p_end, k, k_end
        double delta

    if depth == n_free:
        visited_ptr[0] += 1
        if running > best_total_ptr[0]:
            best_total_ptr[0] = running
            for i in range(n_free):
                best_free_out[i] = assign[n_fixed + i]
        return

    u = n_fixed + depth
    p = pool_off[depth]
    p_end = pool_off[depth + 1]
    k_end = edge_off[depth + 1]
    while p < p_end:
        m = pool_data[p]
        if used[m] == 0:
            delta = 0.0
            k = edge_off[depth]
            while k < k_end:
                delta += scores[edge_base[k] + assign[edge_other[k]] * m_len + m]
                k += 1
            assign[u] = m
            used[m] = 1
            _dfs_exhaustive(
                depth + 1, n_free, n_fixed, m_len,
                pool_off, pool_data, edge_off, edge_other, edge_base,
                scores, assign, used, running + delta,
                best_total_ptr, best_free_out, visited_ptr,
            )
            used[m] = 0
        p += 1


@cython.boundscheck(False)
@cython.wraparound(False)
def solve_exhaustive_flat(
    int start_depth,
    int n_free,
    int n_fixed,
    int k_len,
    int m_len,
    double start_running,
    int[::1] init_assign,
    unsigned char[::1] init_used,
    int[::1] pool_off,
    int[::1] pool_data,
    int[::1] edge_off,
    int[::1] edge_other,
    int[::1] edge_base,
    double[::1] scores,
):
    """Zero-allocation exhaustive DFS in exact lexicographic pool order (nogil)."""
    cdef:
        int* assign = <int*>malloc(k_len * sizeof(int))
        unsigned char* used = <unsigned char*>malloc(m_len * sizeof(unsigned char))
        np.ndarray[np.int32_t, ndim=1] best_free_arr = np.zeros(n_free, dtype=np.int32)
        int[::1] best_free_view = best_free_arr
        double best_total = -1.0
        long long visited = 0
        int i

    if assign == NULL or used == NULL:
        if assign != NULL: free(assign)
        if used != NULL: free(used)
        raise MemoryError()

    try:
        for i in range(k_len):
            assign[i] = init_assign[i]
        for i in range(m_len):
            used[i] = init_used[i]

        with nogil:
            _dfs_exhaustive(
                start_depth, n_free, n_fixed, m_len,
                &pool_off[0],
                &pool_data[0] if pool_data.shape[0] > 0 else NULL,
                &edge_off[0],
                &edge_other[0] if edge_other.shape[0] > 0 else NULL,
                &edge_base[0] if edge_base.shape[0] > 0 else NULL,
                &scores[0] if scores.shape[0] > 0 else NULL,
                assign, used, start_running,
                &best_total,
                &best_free_view[0] if n_free > 0 else NULL,
                &visited,
            )
    finally:
        free(assign)
        free(used)

    return best_total, best_free_arr, visited
