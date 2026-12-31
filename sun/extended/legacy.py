"""Resolve ties at the far cutoff following the NumPy 1.22 order used in Sun et al.
Reference https://github.com/numpy/numpy/blob/v1.22.4/numpy/core/src/npysort/selection.c.src
This is for finite, nonnegative distances only.
"""

import numpy as np


def farthest(x, n):
    if not len(x):
        return np.array([], dtype=int)
    k = len(x) - n
    idx = np.argpartition(x, k)
    if k == 0 or x[idx[:k]].max() < x[idx[k]]:
        return idx[k:]
    if k < 3:
        ids = list(range(len(x)))
        for j in range(k):
            m = min(range(j, len(ids)), key=lambda i: x[ids[i]])
            ids[m], ids[j] = ids[j], ids[m]
        return np.asarray(ids[k:])
    if n == 1:
        return np.array([len(x) - 1 - np.argmax(x[::-1])])
    a = list(enumerate(x.tolist()))
    l, r = 0, len(a) - 1
    while r - l >= 2:
        mid = (l + r) // 2
        for i, j in [(r, mid), (r, l), (l, mid)]:
            if a[i][1] < a[j][1]:
                a[i], a[j] = a[j], a[i]
        a[l + 1], a[mid] = a[mid], a[l + 1]
        pivot = a[l][1]
        i, j = l + 2, r - 1
        while True:
            while a[i][1] < pivot:
                i += 1
            while a[j][1] > pivot:
                j -= 1
            if i > j:
                break
            a[i], a[j] = a[j], a[i]
            i += 1
            j -= 1
        a[l], a[j] = a[j], a[l]
        if j == k:
            break
        if j > k:
            r = j - 1
        else:
            l = i
    if r == l + 1 and a[r][1] < a[l][1]:
        a[l], a[r] = a[r], a[l]
    result = np.array([v[0] for v in a[k:]])
    assert np.array_equal(np.sort(x[result]), np.sort(x[idx[k:]]))
    return result
