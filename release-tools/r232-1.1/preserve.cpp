#include <genopack/colstore.hpp>
#include <genopack/toc.hpp>
#include <genopack/section_checksum.hpp>
#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>
using namespace genopack;
using namespace std;
void need(bool ok, const char* error) { if (!ok) throw runtime_error(error); }
struct Pack {
    MmapFileReader file;
    Toc toc;
    ColStoreReader col;
    explicit Pack(const char* path) {
        file.open(path);
        toc = TocReader::read(file);
        auto sections = toc.find_by_type(SEC_QCOL);
        need(sections.size() <= 1, "multiple QCOL sections require review");
        if (!sections.empty()) {
            auto d = sections.front();
            col.open(file.data(), d->file_offset, d->compressed_size);
            need(col.verify_checksums(), "QCOL column checksum mismatch");
        }
    }
};
ColumnKey key(const ColStoreReader::ColumnView& c) {
    return {string(c.axis),string(c.tool),string(c.method),c.unit,c.version,c.ref_db_hash,
            c.core_model_hash,c.calibration_hash,string(c.label)};
}
int main(int argc, char** argv) {
    need(argc==5, "source candidate genome_ids check|repair");
    bool mutate=string(argv[4])=="repair";
    need(mutate||string(argv[4])=="check","invalid mode");
    need(!filesystem::equivalent(argv[1],argv[2]),"source aliases output");
    Pack src(argv[1]), dst(argv[2]);
    if (!src.col.is_open()) {
        cout<<"source uses legacy or absent QUAL; decoded verification required\n";
        return 0;
    }
    ifstream f(argv[3]); set<uint64_t> selected;
    uint64_t id;
    while(f>>id) need(selected.insert(id).second,"duplicate selected id");
    need(f.eof()&&!selected.empty(),"invalid selected ids");
    vector<uint32_t> indices; vector<uint64_t> ids;
    for(auto g:selected) {
        auto row=src.col.row_index(g);
        if(row>=0){ indices.push_back(row);ids.push_back(g); }
    }
    if(ids.empty() && !dst.col.is_open()) { cout<<"no selected QCOL rows\n";return 0;}
    need(dst.col.is_open() && ids.size()==dst.col.n_rows(),"QCOL row count mismatch");
    for(size_t i=0;i<ids.size();i++)need(dst.col.row_key(i)==ids[i],"QCOL row identity mismatch");
    ColStoreWriter out(SEC_QCOL);out.set_rows(ids);
    bool same=src.col.n_columns()==dst.col.n_columns();
    for(uint32_t j=0;j<src.col.n_columns();j++){
        auto a=src.col.column(j);
        auto n=dtype_size(a.dtype);
        need(n && column_identity_hash(key(a))==a.identity_hash,"invalid source identity");
        auto dest_index=dst.col.find_column(a.identity_hash);
        bool column_same=dest_index>=0;
        ColStoreReader::ColumnView b;
        if(column_same) {
            b=dst.col.column(dest_index);
            column_same=(a.dtype==b.dtype && a.label==b.label && a.axis==b.axis && a.tool==b.tool && a.method==b.method && a.unit==b.unit && a.version==b.version && a.ref_db_hash==b.ref_db_hash && a.core_model_hash==b.core_model_hash && a.calibration_hash==b.calibration_hash);
        }
        vector<uint8_t> values(n*ids.size()),present(ids.size());
        for(size_t i=0;i<indices.size();i++){
            auto r=indices[i];
            auto p=a.values+n*r;
            memcpy(values.data()+n*i,p,n);present[i]=a.present(r);
            if(column_same && (a.present(r)!=b.present(i)||memcmp(p,b.values+n*i,n)))column_same=false;
        }
        if(!column_same)cerr<<"differing column "<<a.method<<" model="<<a.core_model_hash<<"\n";
        same &= column_same;
        if(mutate)out.add_column_raw(key(a),a.dtype,values.data(),ids.size(),present);
    }
    if(!same && !mutate)throw runtime_error("source QCOL projection mismatch");
    if(!same) {
        AppendWriter writer;writer.open_append(argv[2]);
        auto replacement=out.finalize(writer,dst.toc.next_section_id());
        writer.flush();stamp_section_checksums(argv[2],span<SectionDesc>(&replacement,1));
        need(any_of(begin(replacement.checksum),end(replacement.checksum),[](auto b){return b!=0;}),"QCOL checksum absent");
        TocWriter toc;
        for(auto& d:dst.toc.sections)toc.add_section(d.type==SEC_QCOL?replacement:d);
        auto h=dst.toc.header;
        auto tail=dst.file.ptr_at<TailLocator>(dst.file.size()-sizeof(TailLocator));
        auto fh=dst.file.ptr_at<FileHeader>(0);
        toc.finalize(writer,h.generation+1,h.live_genome_count,h.total_genome_count,tail->toc_offset,h.catalog_root_section_id,h.accession_root_section_id,h.tombstone_root_section_id,fh->file_uuid_lo,fh->file_uuid_hi);
        writer.flush();
    }
    cout<<"rows="<<ids.size()<<" columns="<<src.col.n_columns()<<" appended="<<(!same)<<"\n";
}
