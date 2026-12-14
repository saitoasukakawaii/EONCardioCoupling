#pragma once
#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace eon::cardio::coupling::linearization {
// Indices refer to independent native rows, never physical trace aliases.
enum class FsiFieldGroup : std::size_t { velocity,pressure,mesh,structure };
inline constexpr std::array<const char*,4> fsi_field_names{{"velocity","pressure","mesh","structure"}};
using FsiFieldPartition=std::array<std::vector<std::size_t>,4>;
inline FsiFieldPartition make_fsi_field_partition(const std::vector<FsiFieldGroup>& groups){
    if(groups.empty())throw std::invalid_argument("Empty FSI field partition");
    FsiFieldPartition result;
    for(std::size_t i=0;i<groups.size();++i){
        const auto field=static_cast<std::size_t>(groups[i]);
        if(field>=result.size())throw std::invalid_argument("Unknown FSI field group");
        result[field].push_back(i);
    }
    return result;
}
// A four-field preconditioner cannot silently drop or duplicate any row.
// Empty fields are valid in an exact action receipt, not in this split PC.
inline void validate_fsi_field_partition(const FsiFieldPartition& partition,std::size_t n,bool require_nonempty=true){
    if(!n)throw std::invalid_argument("Empty FSI field partition");
    std::vector<unsigned char> seen(n,0);
    for(const auto& field:partition){
        if(require_nonempty&&field.empty())throw std::invalid_argument("Empty FSI preconditioner field");
        for(std::size_t i=0;i<field.size();++i){
            const auto row=field[i];
            if(row>=n||(i&&field[i-1]>=row)||seen[row])
                throw std::invalid_argument("Duplicate, unsorted or out-of-range FSI field row");
            seen[row]=1;
        }
    }
    for(auto row:seen)if(!row)throw std::invalid_argument("Uncovered independent FSI row");
}
} // namespace eon::cardio::coupling::linearization
