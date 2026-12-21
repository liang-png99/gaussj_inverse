# gaussj 求 4×4 反矩陣

用 Fortran 寫的 Gauss-Jordan 消去法（完全主元），求 4×4 矩陣的反矩陣並驗算。

- `inverse4.f90`：程式碼
- `index.html`：計算過程、答案與驗算的網頁

## 編譯與執行

```
gfortran -Wall -o inverse4 inverse4.f90
./inverse4
```

要換矩陣，修改主程式裡的 `a(1,:)` 到 `a(4,:)`，再重新編譯。`index.html` 不會自動更新。
