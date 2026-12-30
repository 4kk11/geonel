// ---------------------------------------------------------------- the two orders of the turning points, for whole solids (2026-12-11)
// nurbs_ssi.hpp closes the search of two patches with the turning points of one of six functions; where none ends in
// the first round, the second round asks first the function whose search got furthest (nssi_detail::ssiTurnOrder();
// off: the old order). Another function may then close the search - other points on the same curves. A solid read
// with tangent edges (a torus and the auxiliary surface through the circle along which it touches its neighbour: the
// pairs for which this was measured) must be the same solid either way:
//   - read or refused the same, refused in the same words;
//   - the same numbers of faces, edges and vertices, the vertices in the same boxes bit for bit (the vertices are
//     found by the search of three surfaces, which the order does not touch);
//   - the volume the known one, and the two volumes within rounding of each other (bit for bit where no pair of
//     the solid needed the second round: then nothing differs).
static void testTurnOrderRead() {
  std::printf("[the two orders of the turning points: a solid with tangent edges read both ways]\n");
  struct F { const char* name; std::string text; double V; };  // V < 0: must be refused
  std::vector<F> fs;
  fs.push_back({"pipe and a quarter bend", bendFile(2, 1), bendVolume(2, 1)});
  fs.push_back({"pipe and a half bend", bendFile(2, 2), bendVolume(2, 2)});
  fs.push_back({"S-shaped pipe", sBendFile(), sBendVolume()});
  fs.push_back({"peanut with a draft", peanutFile(1.2), peanutVolume(0, 1.2)});
  // (degenerate: surfaces that do not touch where the file says they do - refused, the same words either way)
  fs.push_back({"S-shaped pipe: one tube's radius off by 1e-3", sBendFile(1e-3), -1});
  fs.push_back({"peanut: one cone's radius off by 1e-3", peanutFile(1.2, 1e-3), -1});
  int readN = 0, refusedN = 0, withSecond = 0; double secOld = 0, secNew = 0;
  for (const F& f : fs) {
    Read r[2]; long long second[2] = {0, 0};
    for (int on = 0; on < 2; ++on) { const bool was = nssi_detail::ssiTurnOrder(); nssi_detail::ssiTurnOrder() = on != 0; const long long before = nssi_detail::ssiTurnSecond(); const double t0 = now();
      r[on] = readText(f.text); (on ? secNew : secOld) += now() - t0; second[on] = nssi_detail::ssiTurnSecond() - before; nssi_detail::ssiTurnOrder() = was; }
    bool good = r[0].ok == r[1].ok && r[0].ok == (f.V >= 0);
    if (good && !r[0].ok) { good = r[0].why == r[1].why && r[0].why.find("THROWN") == std::string::npos; ++refusedN; }
    if (good && r[0].ok) {
      ++readN; if (second[0] > 0 || second[1] > 0) ++withSecond;
      const TbCounts a = tbCounts(r[0].T), b = tbCounts(r[1].T); good = a.faces == b.faces && a.edges == b.edges && a.vertices == b.vertices && a.surfaces == b.surfaces && r[0].T.vertices.size() == r[1].T.vertices.size();
      if (good) for (size_t v = 0; v < r[0].T.vertices.size(); ++v) for (int k = 0; k < 6; ++k) good = good && r[0].T.vertices[v].pt.x[k].lo == r[1].T.vertices[v].pt.x[k].lo && r[0].T.vertices[v].pt.x[k].hi == r[1].T.vertices[v].pt.x[k].hi;
      const TbVolume va = tbVolume(r[0].T), vb = tbVolume(r[1].T);
      good = good && near(va.mean(), f.V, 1e-9) && near(vb.mean(), f.V, 1e-9) && std::fabs(va.mean() - vb.mean()) <= 1e-12 * std::fabs(f.V);
      if (second[0] == 0 && second[1] == 0) for (int k = 0; k < 3; ++k) good = good && va.v[k] == vb.v[k];
    }
    CHECK(good); CHECK((second[0] > 0) == (second[1] > 0));
    if (!good) std::printf("    %s: the old order %s | the new %s\n", f.name, r[0].ok ? "read" : r[0].why.substr(0, 160).c_str(), r[1].ok ? "read" : r[1].why.substr(0, 160).c_str());
  }
  std::printf("  %zu files: %d read the same solid either way (%d of them with a pair of patches that needed the second round), %d refused in the same words; the old order %.1f s, the new %.1f s\n", fs.size(), readN, withSecond, refusedN, secOld, secNew);
  CHECK(readN == 4); CHECK(refusedN == 2);
}
