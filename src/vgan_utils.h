#pragma once
#include "HaploCart.h"
#include "path_string.hpp"
#include <boost/range/adaptor/reversed.hpp>

inline const tuple<string, string, vector<int>> reconstruct_graph_sequence(const bdsg::HashGraph &graph, const auto &path, const string &algnseq)

{
    string graph_seq = "";
    string read_seq = algnseq;
    vector<int> mppg_sizes;
    int mppg_counter=0;
    int edit_counter=0;

    string appended = "";

     // Loop over mappings to nodes
    string ps = vg::algorithms::path_string(graph, path);

      auto mppgs = path.mapping();
      int f=0;
      for (auto mppg : mppgs) {

      string node_seq = graph.get_sequence(graph.get_handle(mppg.position().node_id(), mppg.position().is_reverse()));

      int aligned_length = 0; // Initialize aligned_length
      RepeatedPtrField<vg::Edit> ed = mppg.edit();
          edit_counter = 0;
          int offset = mppg.position().offset();
          // Loop over each edit in a node mapping
          for (const auto edit : ed) {
              const int32 to_length = edit.to_length();
              const int32 from_length = edit.from_length();
              const string edit_sequence = edit.sequence();
              

              // If we see an insertion in the read at the first edit of the first mapping, or last edit of the last mapping, it's a softclip.
              const bool softclip = (mppg_counter == 0 && offset == 0 && edit_counter == 0 && from_length == 0 && to_length > 0 && vg::io::edit_is_insertion(edit)) ||
                                (mppg_counter == mppgs.size()-1 && offset == 0 && edit_counter == ed.size() && from_length == 0 && to_length > 0 && vg::io::edit_is_insertion(edit));

          if (vg::io::edit_is_match(edit) || vg::io::edit_is_sub(edit)) {
              graph_seq += node_seq.substr(offset, from_length);
              aligned_length = node_seq.substr(offset, from_length).size();
             

                                                                        }

          else if (vg::io::edit_is_insertion(edit)) {
              if (softclip) {
                   // Annotate with an S for downstream use
                   graph_seq += string(to_length, 'S');
                   aligned_length = to_length;
                   

                            }
              else {
                   graph_seq += string(to_length, '-');
                   aligned_length = to_length;
    

                   }
                                                    }

          else if (vg::io::edit_is_deletion(edit)) {
              graph_seq += node_seq.substr(offset, from_length);
              aligned_length = node_seq.substr(offset, from_length).size();
              ps.insert(f, string(from_length, '-'));
                                                   }
          offset += from_length;
          f+=from_length;
          
          mppg_sizes.emplace_back(aligned_length);
                               }
                                          }


    const tuple<string, string, vector<int>> seq_tuple = make_tuple(graph_seq, ps, mppg_sizes);
    return seq_tuple;
}

// Fixed copy of reconstruct_graph_sequence() for euka, soibean and keelime ONLY.
// The original above is left untouched because HaploCart, TrailMix (precompute.h) and gam2prof depend on its exact output.
// Same return value and layout (graph_seq, read_seq with '-' for deletions, one mppg_sizes entry per edit). Two fixes:
//  1. Soft clips: mppg_counter and edit_counter were never incremented, so a trailing clip (last edit of the last mapping)
//     was never labelled 'S' (and `edit_counter == ed.size()` can never be true for an index), while an insertion at the
//     first edit of ANY mapping with offset 0 was labelled 'S'. Now: an insertion that is the very first edit of the
//     alignment, or the very last edit, is a soft clip.
//  2. Deletion placement in read_seq: `f` (insert position in the read-side string) advanced by from_length only, so after
//     an insertion every later deletion '-' was inserted too early. It now advances by to_length for match/sub/insertion
//     and by from_length for a deletion (skipping the '-' just inserted).
inline const tuple<string, string, vector<int>> reconstruct_graph_sequence_fixed(const bdsg::HashGraph &graph, const auto &path, const string &algnseq)
{
    string graph_seq = "";
    vector<int> mppg_sizes;
    string ps = vg::algorithms::path_string(graph, path);

    const auto &mppgs = path.mapping();
    const int n_mappings = mppgs.size();
    size_t f = 0;
    for (int mi = 0; mi < n_mappings; ++mi) {
        const auto &mppg = mppgs[mi];
        const string node_seq = graph.get_sequence(graph.get_handle(mppg.position().node_id(), mppg.position().is_reverse()));
        const auto &ed = mppg.edit();
        const int n_edits = ed.size();
        int offset = mppg.position().offset();

        for (int ei = 0; ei < n_edits; ++ei) {
            const auto &edit = ed[ei];
            const int32 to_length = edit.to_length();
            const int32 from_length = edit.from_length();
            int aligned_length = 0;

            const bool first_edit = (mi == 0 && ei == 0);
            const bool last_edit  = (mi == n_mappings - 1 && ei == n_edits - 1);
            const bool is_ins = vg::io::edit_is_insertion(edit);
            const bool softclip = is_ins && (first_edit || last_edit);

            if (vg::io::edit_is_match(edit) || vg::io::edit_is_sub(edit)) {
                const string s = node_seq.substr(offset, from_length);
                graph_seq += s;
                aligned_length = s.size();
                f += to_length;
            } else if (is_ins) {
                graph_seq += string(to_length, softclip ? 'S' : '-');
                aligned_length = to_length;
                f += to_length;
            } else if (vg::io::edit_is_deletion(edit)) {
                const string s = node_seq.substr(offset, from_length);
                graph_seq += s;
                aligned_length = s.size();
                ps.insert(min(f, ps.size()), string(from_length, '-'));
                f += from_length;
            }
            offset += from_length;
            mppg_sizes.emplace_back(aligned_length);
        }
    }
    return make_tuple(graph_seq, ps, mppg_sizes);
}
