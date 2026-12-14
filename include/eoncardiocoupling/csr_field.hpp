#pragma once
#include <eoncardiocoupling/reduced_operator.hpp>

namespace eon::cardio::coupling::linearization {
// Canonical zero-free square CSR. Rows may be empty (or A singular):
// full-field exact action must not assume an invertible local block.
struct CsrFieldMatrix {
    std::vector<std::size_t> row_offsets,column_indices;
    Vector values;
};
inline void validate_csr_field(std::size_t n,const std::vector<std::size_t>& offsets,
    const std::vector<std::size_t>& columns,const Vector& values){
    if(n==std::numeric_limits<std::size_t>::max()||offsets.size()!=n+1||
       offsets.front()!=0||columns.size()!=values.size()||offsets.back()!=values.size())
        throw std::invalid_argument("Invalid CSR field shape");
    for(std::size_t i=0;i<n;++i){
        if(offsets[i]>offsets[i+1]||offsets[i+1]>values.size())
            throw std::invalid_argument("Invalid CSR field row offsets");
        for(std::size_t k=offsets[i];k<offsets[i+1];++k)
            if(columns[k]>=n||(k>offsets[i]&&columns[k-1]>=columns[k])||
               !std::isfinite(values[k])||values[k]==0.)
                throw std::invalid_argument("Invalid canonical CSR field entry");
    }
}
// Exact frozen sparse internal action, with dense small port blocks.
// Never creates a dense internal block or requests a local inverse.
inline DomainActions make_csr_full_field_actions(Vector residual,Vector volume,
    CsrFieldMatrix A,Matrix B,Matrix C,Matrix D){
    const auto n=residual.size(),m=volume.size();
    if(!m)throw std::invalid_argument("CSR domain requires ports");
    validate_csr_field(n,A.row_offsets,A.column_indices,A.values);
    finite_vector(residual,"Nonfinite CSR domain residual");
    finite_vector(volume,"Nonfinite CSR domain volume");
    shape(B,n,m,"CSR F_p shape");shape(C,m,n,"CSR V_x shape");shape(D,m,m,"CSR V_p shape");
    const auto a=std::make_shared<const CsrFieldMatrix>(std::move(A));
    LinearAction internal=[a,n](const Vector& x){
        if(x.size()!=n)throw std::invalid_argument("CSR field direction shape");
        finite_vector(x,"Nonfinite CSR field direction");
        Vector y(n);
        for(std::size_t i=0;i<n;++i)
            for(std::size_t k=a->row_offsets[i];k<a->row_offsets[i+1];++k)
                y[i]+=a->values[k]*x[a->column_indices[k]];
        finite_vector(y,"Nonfinite CSR field product");return y;
    };
    auto product=[](Matrix matrix,std::size_t cols){
        const auto data=std::make_shared<const Matrix>(std::move(matrix));
        return LinearAction([data,cols](const Vector& x){
            if(x.size()!=cols)throw std::invalid_argument("CSR port direction shape");
            finite_vector(x,"Nonfinite CSR port direction");
            Vector y(data->size());
            for(std::size_t i=0;i<data->size();++i)
                for(std::size_t j=0;j<cols;++j)y[i]+=(*data)[i][j]*x[j];
            finite_vector(y,"Nonfinite CSR port product");return y;
        });
    };
    return {std::move(residual),std::move(volume),std::move(internal),{},
            product(std::move(B),m),product(std::move(C),n),product(std::move(D),m)};
}
} // namespace eon::cardio::coupling::linearization
