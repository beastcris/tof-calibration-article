"""Два плоских участка с шумом. Сравнение трёх способов голосования RANSAC."""

import argparse
import os
from itertools import combinations
from pathlib import Path

# Для небольших матричных произведений достаточно одного потока.
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(variable, "1")

import numpy as np


TRIPLES = 1200
SAMPLE_SIZE = 1700
SHORTLIST = 10
TOLERANCE = 10
REFINEMENTS = 10
RUNS = 30


def generate_cloud():
    """Один и тот же искусственный снимок для всех запусков."""
    rng = np.random.default_rng(42)

    def surface(n, height):
        xy = rng.uniform(-500, 500, size=(n, 2))
        z = rng.normal(height, 3, size=n)
        return np.column_stack((xy, z))

    lower = surface(5000, 0)
    upper = surface(4700, 250)
    background = rng.uniform([-500, -500, -100], [500, 500, 350], size=(2300, 3))
    return rng.permutation(np.vstack((lower, upper, background))).round(6)


def save_cloud(points, path):
    """Записать ровно те координаты, которые передаются в RANSAC."""
    header = (
        "ply\nformat ascii 1.0\ncomment synthetic example\n"
        f"element vertex {len(points)}\n"
        "property double x\nproperty double y\nproperty double z\nend_header"
    )
    with path.open("x", encoding="ascii", newline="\n") as out:
        np.savetxt(out, points, fmt="%.6f", header=header, comments="")


def refine(points, normal, offset):
    """Десять уточнений плоскости методом наименьших квадратов."""
    for _ in range(REFINEMENTS):
        selected = points[np.abs(points @ normal - offset) < TOLERANCE]
        if len(selected) < 3:
            raise ValueError("Недостаточно точек для уточнения")
        normal = np.linalg.eigh(np.cov(selected.T))[1][:, 0]
        offset = selected.mean(axis=0) @ normal
    return np.abs(points @ normal - offset) < TOLERANCE


def trial(points, seed):
    """Тройки общие для всех способов, подвыборка общая для А и Б."""
    rng = np.random.default_rng(seed)
    sample = points[rng.choice(len(points), SAMPLE_SIZE, replace=False)]
    triples = points[rng.integers(len(points), size=(TRIPLES, 3))]
    normals = np.cross(triples[:, 1] - triples[:, 0], triples[:, 2] - triples[:, 0])
    lengths = np.linalg.norm(normals, axis=1)
    usable = lengths > 1e-5
    if usable.sum() < SHORTLIST:
        raise ValueError("Недостаточно невырожденных троек")
    # Номер гипотезы начинается с единицы и сохраняется при фильтрации.
    numbers = np.flatnonzero(usable) + 1
    normals = normals[usable] / lengths[usable, None]
    offsets = (normals * triples[usable, 0]).sum(axis=1)
    votes = (np.abs(sample @ normals.T - offsets) < TOLERANCE).sum(axis=0)
    # При ничьей на первом этапе предпочтение получает более ранняя тройка.
    top = np.argsort(-votes, kind="stable")[:SHORTLIST]
    full = (np.abs(points @ normals[top].T - offsets[top]) < TOLERANCE).sum(axis=0)
    a, b = top[0], top[full.argmax()]

    # Вариант В. Части облака ограничивают объём временных массивов.
    scores = np.zeros(len(normals), dtype=np.int64)
    for start in range(0, len(points), 1000):
        chunk = points[start:start + 1000]
        scores += (np.abs(chunk @ normals.T - offsets) < TOLERANCE).sum(axis=0)
    c = scores.argmax()
    winners = [a, b, c]
    masks = [refine(points, normals[i], offsets[i]) for i in winners]
    results = zip(numbers[winners], votes[winners], scores[winners], masks)
    # При равенстве полных оценок достаточно сохранить одного из лидеров.
    return list(results), bool(full.max() < scores[c])


def strong_difference(a, b):
    """J < 0,5. Непустые маски относятся к одному и тому же облаку."""
    return 2 * np.count_nonzero(a & b) < np.count_nonzero(a | b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save-cloud", type=Path, metavar="FILE.ply",
                        help="Сохранить синтетическое облако в новый файл PLY")
    parser.add_argument("--check", action="store_true",
                        help="Сверить результаты с контрольными значениями из инструкции")
    args = parser.parse_args()
    points = generate_cloud()
    if args.save_cloud:
        try:
            save_cloud(points, args.save_cloud)
        except OSError as error:
            parser.error(str(error))

    print(f"Синтетическое облако, {len(points)} точек. Первый запуск, seed = 0")
    print("Способ  Гипотеза  Из 1700  Из 12000  После уточнения  Медиана Z")
    methods = ["А", "Б", "В"]
    history = {key: [] for key in methods}
    misses = 0
    for seed in range(RUNS):
        results, missed = trial(points, seed)
        misses += missed
        for key, (number, sample, full, mask) in zip(methods, results):
            history[key].append(mask)
            if seed == 0:
                height = np.median(points[mask, 2])
                print(f"{key:>4} {number:>10} {sample:>8} {full:>9} {mask.sum():>16} {height:>10.2f}")

    pairs = RUNS * (RUNS - 1) // 2
    print(f"Сильные расхождения между запусками одного способа, {RUNS} запусков")
    bad = []
    for key, masks in history.items():
        count = sum(strong_difference(x, y) for x, y in combinations(masks, 2))
        bad.append(count)
        print(f"{key} — {count} из {pairs} пар ({count / pairs:.2%})")

    differences = sum(strong_difference(x, y) for x, y in zip(history["Б"], history["В"]))
    print(f"Пропуски максимума до уточнения в Б — {misses} из {RUNS}")
    print(f"Сильные расхождения Б и В после уточнения — {differences} из {RUNS}")

    if args.check:
        expected = ([104, 81, 0], 3, 3)
        actual = (bad, misses, differences)
        if actual != expected:
            raise SystemExit(f"Ожидалось {expected}, получено {actual}")
        print("Контрольные значения синтетического примера совпали.")


if __name__ == "__main__":
    main()
