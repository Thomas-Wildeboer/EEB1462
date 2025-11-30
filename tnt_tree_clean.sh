#!/bin/bash

first_tree_only() {
    local s="$1"
    local out=""
    local depth=0
    local len=${#s}
    local i ch

    for ((i = 0; i < len; i++)); do
        ch=${s:i:1}
        case "$ch" in
            '(')
                depth=$((depth + 1))
                out+="$ch"
                ;;
            ')')
                depth=$((depth - 1))
                out+="$ch"
                ;;
            ',')
                if (( depth == 0 )); then
                    # comma separating different trees, stop here
                    break
                else
                    out+="$ch"
                fi
                ;;
            *)
                out+="$ch"
                ;;
        esac
    done

    # drop any TNT "*" marker
    out=${out//\*/}

    # ensure a terminating semicolon
    case "$out" in
        *';') ;; 
        *) out="${out};" ;;
    esac

    printf '%s\n' "$out"
}

get_trees() {
    local file_name="$1"
    local only_trees=()

    while IFS= read -r line; do
        if [[ $line == \(* ]]; then
            only_trees+=("$line")
        fi
    done < "$file_name"

    echo "${only_trees[@]}"
}

regex_trees() {
    local text="$1"
    text=$(echo "$text" | sed -E 's/\[[0-9]{1,3}\]//g; s/ ;/;/g; s/=/:/g; s/ :/:/g; s/ \)/)/g; s/ /,/g; s/\)\(/),(/g; s/(:[0-9]{1,3})\/([0-9]{1,3})/\2\1/g; s/\///g; s/\?//g')
    echo "$text"
}

tnttre_list() {
    local tnttre_files=()
    for file in *.tnttre; do
        if [[ -e $file ]]; then
            tnttre_files+=("$file")
        fi
    done
    echo "${tnttre_files[@]}"
}

write_trees() {
    local in_tree="$1"
    local tre_name="$2"

    local done
    done=$(get_trees "$in_tree")
    local tree_strings
    tree_strings=$(printf "%s\n" "$done")
    local tr_str
    tr_str=$(regex_trees "$tree_strings")

    # keep only the first tree
    local first_only
    first_only=$(first_tree_only "$tr_str")

    echo "$first_only" > "$tre_name"
}

tnt_all() {
    local all
    all=$(tnttre_list)
    for i in $all; do
        local i_tre="${i}.tre"
        write_trees "$i" "$i_tre"
    done
}

tnt_all
echo "Enjoy your trees!"
