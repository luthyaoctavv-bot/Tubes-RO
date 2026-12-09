from collections import deque


class MaxFlowPDAM:

  def __init__(self, nodes):
    self.nodes = nodes
    # Struktur: capacity[u][v] = kapasitas maksimum (arc capacity)
    self.capacity = {u: {} for u in nodes}
    # Menyimpan aliran aktual yang melewati arc u -> v
    self.flow = {u: {} for u in nodes}

  def add_edge(self, u, v, cap):
    self.capacity[u][v] = self.capacity[u].get(v, 0.0) + float(cap)
    self.flow[u][v] = self.flow[u].get(v, 0.0)
    # Pastikan edge balik ada di struktur residual (kapasitas awal 0.0)
    if u not in self.capacity[v]:
      self.capacity[v][u] = 0.0
    if u not in self.flow[v]:
      self.flow[v][u] = 0.0

  def _residual_cap(self, u, v):
    # Aman meskipun arc (u, v) tidak terdaftar langsung
    cap = self.capacity.get(u, {}).get(v, 0.0)
    flw = self.flow.get(u, {}).get(v, 0.0)
    return cap - flw

  def _find_augmenting_path(self, source, sink):
    parent = {node: None for node in self.nodes}
    visited = {node: False for node in self.nodes}

    queue = deque([source])
    visited[source] = True

    while queue:
      u = queue.popleft()
      for v in self.nodes:
        if not visited[v] and self._residual_cap(u, v) > 1e-9:
          parent[v] = u
          visited[v] = True
          if v == sink:
            path = []
            curr = sink
            while curr is not None:
              path.append(curr)
              curr = parent[curr]
            path.reverse()
            return path
          queue.append(v)

    return None

  def print_state(self, iteration, path=None, bottleneck=None, total_flow=0.0):
    print("=" * 65)
    if iteration == 0:
      print("KONDISI AWAL (ITERASI 0 - SEBELUM OPTIMASI)")
    else:
      print(f"HASIL ITERASI KE-{iteration}")
      print(f"Jalur Augmenting : {' -> '.join(path)}")
      print(f"Bottleneck Flow  : {bottleneck:.3f}")
    print(f"Total Flow Saat Ini: {total_flow:.3f}")
    print("-" * 65)
    print(f"{'Asal':<24} {'Tujuan':<18} {'Flow':>10} {'Kapasitas':>12}")
    print("-" * 65)
    for u in self.nodes:
      for v, cap in self.capacity[u].items():
        if cap > 0 or self.flow[u][v] > 0:
          f_val = max(0.0, self.flow[u][v])
          print(f"{u:<24} {v:<18} {f_val:>10.3f} {cap:>12.3f}")
    print("=" * 65)

  def solve(self, source, sink, jeda_per_iterasi=True):
    total_flow = 0.0
    iteration = 0

    self.print_state(iteration=0, total_flow=total_flow)
    if jeda_per_iterasi:
      input("Tekan ENTER untuk memulai Iterasi ke-1...")

    while True:
      path = self._find_augmenting_path(source, sink)
      if path is None:
        print(
            "\nTidak ada lagi jalur augmenting yang tersedia. Optimasi selesai!"
        )
        break

      iteration += 1

      bottleneck = float("inf")
      for i in range(len(path) - 1):
        u, v = path[i], path[i + 1]
        bottleneck = min(bottleneck, self._residual_cap(u, v))

      for i in range(len(path) - 1):
        u, v = path[i], path[i + 1]
        self.flow[u][v] += bottleneck
        self.flow[v][u] -= bottleneck

      total_flow += bottleneck

      self.print_state(
          iteration=iteration,
          path=path,
          bottleneck=bottleneck,
          total_flow=total_flow,
      )

      if jeda_per_iterasi:
        input(
            f"Iterasi ke-{iteration} selesai. Tekan ENTER untuk lanjut ke iterasi"
            " berikutnya..."
        )

    print(f"\nMAXIMUM FLOW OPTIMAL (S -> T): {total_flow:.3f}")
    return total_flow


if __name__ == "__main__":
  nodes = [
      "PDAM Surya Sembada (S)",
      "Ngagel II",
      "Ngagel I",
      "Karang Pilang III",
      "Zona 3",
      "Zona 1",
      "Zona 2",
      "Konsumen (T)",
  ]

  net = MaxFlowPDAM(nodes)

  # 1. Source -> Instalasi Pengolahan
  net.add_edge("PDAM Surya Sembada (S)", "Ngagel II", 431)
  net.add_edge("PDAM Surya Sembada (S)", "Ngagel I", 5739)
  net.add_edge("PDAM Surya Sembada (S)", "Karang Pilang III", 5534)

  # 2. Instalasi Pengolahan -> Zona
  net.add_edge("Ngagel II", "Zona 3", 431)
  net.add_edge("Ngagel II", "Zona 1", 0)

  net.add_edge("Ngagel I", "Zona 3", 996.47)
  net.add_edge("Ngagel I", "Zona 1", 3501.91)

  net.add_edge("Karang Pilang III", "Zona 1", 0)
  net.add_edge("Karang Pilang III", "Zona 2", 4230.794)

  # 3. Zona -> Konsumen (Sink)
  net.add_edge("Zona 3", "Konsumen (T)", 2306.373)
  net.add_edge("Zona 1", "Konsumen (T)", 3501.910)
  net.add_edge("Zona 2", "Konsumen (T)", 4230.794)

  net.solve(
      source="PDAM Surya Sembada (S)",
      sink="Konsumen (T)",
      jeda_per_iterasi=True,
  )